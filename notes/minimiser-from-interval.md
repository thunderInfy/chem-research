# Gap and density of the self-consistent minimiser, from an interval for the energy

*Status: paper proofs by one of us, not yet read by anyone else. The numbers in section 6 are computed with rounding control by [`experiments/minimiser_gap/evaluate.py`](../experiments/minimiser_gap/evaluate.py) from the records of the certificates. The model is reduced Hartree-Fock, without exchange and correlation; nothing here is about a real crystal.*

**Answer.** Our certificates prove lower ≤ inf 𝓔 ≤ upper, and a gap for the operator made with a trial density s. With w = upper − lower this also settles the minimiser:

- it exists, and its density ρ\* satisfies ‖ρ\*−s‖_h ≤ √(2w) (Theorems 1 and 2);
- the bounds of levels n and n+1 move by at most 0.0019 Ry when the trial operator is replaced by the minimiser's own (Theorem 4; at most 0.0009 Ry for argon and fcc helium);
- so the self-consistent operator has an indirect gap of at least **0.128806 Ry** (argon), **0.130812 Ry** (fcc helium) and **0.129265 Ry** (hcp helium), the minimiser is its spectral projector, and it is unique as a state.

For a crystal whose bands overlap (section 7), fixing n pairs at every k gives a strictly higher infimum. The conjecture that *no* method can then close the interval is false as worded; what is true is stated there.

| | statement | label |
|---|---|---|
| Thm 1 | a minimiser exists, one density | proved |
| Thm 2 | D(ρ−ρ\*) ≤ 2w, and the same for s | proved; for s, given how the lower end was proved |
| Lemma 3 | form bounds, two routes evaluated and one not | proved |
| Thm 4 | levels of H_{ρ\*}, spectral projector, uniqueness | proved |
| Thm 5 | distance of states, expectation values | proved |
| §6 | numbers | computed with rounding control; inputs are records of programs |
| Thm 6 | the restricted problem: equality if and only if no overlap | proved |
| §7, last part | the interval can in principle be closed by other states | proved as an identity; no algorithm, no run |

## 0. Setting

Units are Ry, as in [`gap-route.md`](gap-route.md). B is the zone, ⨍ the mean over it, Ω the volume of the cell, f_G = ∫_cell f e^{−iG·x}, h_G = 8π/(Ω|G|²) for G ≠ 0, and

    D(f,f) = ‖f‖_h² = Σ_{G≠0} h_G |f_G|².

A state γ is a measurable family of operators 0 ≤ γ_k ≤ 1 on ℓ²(reciprocal lattice) with ⨍Tr γ_k = n. Its density ρ_γ has coefficients 2⨍Σ_{G'} γ_k(G'+G, G'); the 2 is the spin, and ∫ρ_γ = 2n. 𝒦 is the set of states with finite kinetic energy t(γ) = ⨍Tr T_kγ_k, where T_k = |G+k|², and

    𝓔(γ) = 2⨍Tr (T_k + V_nl(k))γ_k + ∫Vρ_γ + ½D(ρ_γ,ρ_γ),     I = inf over 𝒦.

**Hypotheses.** (P1) V is real, V₀ = 0 and Σ|V_G| < ∞. (P2) V_nl(k) = P(k)hP(k)\* with finitely many columns in ℓ², continuous in k in norm, h real symmetric. Both hold for the pseudopotentials we use: V_G is a Gaussian times a polynomial, plus a Gaussian times 1/|G|²; the columns of P are Gaussians times polynomials, at G + k. n is an integer ≥ 1.

**Finite terms.** Let γ ∈ 𝒦. Then |ρ_G| ≤ 2n, and |G| ≤ |G'+G+k| + |G'+k| with Cauchy-Schwarz gives |G||ρ_G| ≤ 4√(n t(γ)). As Σ_{G≠0}|G|⁻⁴ < ∞, D(ρ_γ,ρ_γ) < ∞. All terms of 𝓔 are finite, so 𝓔 is a quadratic polynomial along every segment in 𝒦. (𝓔)

**Operators.** For real f with ‖f‖_h < ∞ let W_f have coefficients h_G f_G, so that ∫W_f g = D(f,g). By Lemma 3 below, W_f is a form perturbation of T_k with relative bound 0, uniformly in k. So H_f(k) = T_k + V + W_f + V_nl(k) is self-adjoint and bounded below, with form domain 𝒟 = {u : Σ(1+|G|²)|u_G|² < ∞} for every k, and compact resolvent. Its levels λ₁(k) ≤ λ₂(k) ≤ … are continuous in k: ‖(G+k')u‖ and ‖(G+k)u‖ differ by at most |k−k'||u|, and V_nl is continuous, so the forms at k' and k differ by at most η(|k−k'|)·(form at k + C), η → 0; then min-max.

**Identity (Lemma 1 of gap-route.md, without rounding).** For γ ∈ 𝒦 and real s with ‖s‖_h < ∞,

    𝓔(γ) = 2⨍Tr H_sγ_k − ½‖s‖_h² + ½‖ρ_γ − s‖_h².                                   (0)

## 1. A minimiser exists, with one density

**Theorem 1 (proved).** Under (P1), (P2), 𝓔 has a minimiser over 𝒦, and all minimisers have the same density ρ\*.

*Proof. Bounded kinetic energy.* D ≥ 0, so 𝓔(γ) ≥ 2t(γ) − 2n(Σ|V_G| + sup‖V_nl‖). Hence I is finite and a minimising sequence γ^j has t(γ^j) ≤ C.

*Limit.* L^∞ families of bounded operators on a separable space are the dual of L¹(B; trace class), which is separable. So a subsequence converges weak-\* to some γ, and 0 ≤ γ_k ≤ 1 almost everywhere, since both conditions are tested by φ(k)|u⟩⟨u| with φ ≥ 0 and u in a countable dense set.

*No loss of trace.* Let Π_K project on |G| ≤ K. For k in the bounded zone, |G+k| ≥ |G|/2 once K is large, so ⨍Tr(1−Π_K)γ^j_k ≤ 4C/K², uniformly in j. The same holds for γ, as a limit of finite sums. Since Π_K has finite rank, ⨍φ(k)Tr Π_Kγ^j_k → ⨍φ(k)Tr Π_Kγ_k for bounded φ. Therefore

    ⨍φ(k)Tr γ^j_k → ⨍φ(k)Tr γ_k   for every bounded measurable φ.                      (1)

With φ = 1 the mean trace is n. Likewise ρ^j_G → ρ_G for each G: the part of Σ_{G'}γ(G'+G,G') with both indices in |·| ≤ K converges, and by Cauchy-Schwarz the rest is at most 2√(n·4C/K²) in mean.

*Lower semicontinuity.* Kinetic energy: finite partial sums of nonnegative terms converge, so t(γ) ≤ lim inf t(γ^j). The term with D: the same (Fatou). ∫Vρ^j = ΣV_{−G}ρ^j_G converges by dominated convergence, as |ρ^j_G| ≤ 2n. The term of V_nl converges because k ↦ V_nl(k) is a bounded family of finite rank, so it is in L¹(B; trace class). So γ ∈ 𝒦 and 𝓔(γ) ≤ I.

*One density.* For minimisers γ¹, γ² the midpoint is in 𝒦 and 𝓔(midpoint) = I − ⅛D(ρ¹−ρ²,ρ¹−ρ²). So ρ¹_G = ρ²_G for all G ≠ 0. For G = 0 both are 2n. ∎

*Where G = 0 matters.* D does not see constants. Uniqueness of the density needs the fixed number of electrons, and V₀ = 0 is a choice of the zero of energy.

*Known from.* For local potentials Catto, Le Bris and Lions (2001) prove existence and uniqueness of the density, as quoted by Cancès, Deleurence and Lewin (2008), who prove that the state is unique and a spectral projector, with no assumption of a gap (their Theorem 1). Their model has nuclear charges and no V_nl, so we do not cite it for ours. We have read the 2008 paper, not the 2001 one. The proof above is the standard compactness argument.

## 2. Distance of the densities

Write γ\* for a minimiser, H\* = H_{ρ\*}, and w ≥ 𝓔(P) − I for a state P ∈ 𝒦 with density ρ.

**Theorem 2 (proved).**
(a) For γ ∈ 𝒦: ⨍Tr H\*(γ_k − γ\*_k) ≥ 0, and 𝓔(γ) − I = 2⨍Tr H\*(γ−γ\*) + ½‖ρ_γ−ρ\*‖_h². Both terms are ≥ 0.
(b) ‖ρ−ρ\*‖_h² ≤ 2w.
(c) Suppose s is real and the lower end was proved as 2⨍Tr H_sγ_k − ½‖s‖_h² ≥ lower **for every γ ∈ 𝒦**. Then ‖ρ\*−s‖_h² ≤ 2(upper − lower).

*Proof.* (a) Subtract (0) with s = ρ\* for the two states; this is the identity. On the segment γ\* + t(γ−γ\*), 0 < t ≤ 1, which lies in 𝒦, it reads 0 ≤ 2t⨍Tr H\*(γ−γ\*) + ½t²‖ρ_γ−ρ\*‖_h². Divide by t and let t → 0. (b) follows. (c) Put γ\* in (0): upper ≥ 𝓔(γ\*) ≥ lower + ½‖ρ\*−s‖_h². ∎

*Spin and factor.* 2⨍Tr W_fγ_k = ∫W_fρ_γ: the derivative of ½D is carried by the same factor 2 as the kinetic energy, because ρ contains it. With a density per spin the constant would be different.

*(c) for our records.* In Theorem A of `gap-route.md` the term ½‖ρ_γ−s‖_h² is dropped after Lemma 1, and what remains is bounded for each γ by a number that does not depend on γ. The rounding θ of the potential enters as |∫θρ_γ| ≤ 2nτ and the Taylor polynomials of the projectors as 2|⨍Tr(V_nl−Ṽ)γ_k| ≤ 2ne (Proposition 3 of `gap-route-general.md`), again for each γ. So (c) applies with the recorded ends, for helium and argon. It avoids the detour s → ρ → ρ\*, which would add the recorded ‖ρ−s‖_h ≤ a + 2c_Kq.

*Consequence.* |ρ\*_G − s_G| ≤ √(2w/h_G) = |G|√(wΩ/4π) for each G ≠ 0. This grows with |G|: the Coulomb norm says little about short waves, and nothing pointwise.

*Known from.* The identity is the usual convexity identity; Bordignon et al. (2025), arXiv:2409.11769, Lemma 5, use it for energies. Gontier and Lahbabi, arXiv:1507.00316, use the nonnegativity of both terms for supercells in their proof of convergence. We did not find (c).

## 3. From the Coulomb norm to a form bound

Let u ∈ 𝒟, |u| = 1, p² = ⟨u,T_ku⟩, N = |u|² as a periodic function (∫_cell N = 1).

**Lemma 3 (proved).** For real f with ‖f‖_h ≤ d and every k:

    (a)  |∫W_f|u|²| ≤ d·S(p²)^{1/2},   S(x) = Σ_{G≠0} h_G min(1, 4x/|G|²),
    (b)  S(x) ≤ 4σ₄x,  σ₄ = Σ_{G≠0}h_G/|G|²,  so  |∫W_f|u|²| ≤ 2d√σ₄·p ≤ εp² + d²σ₄/ε  for every ε > 0.
         With ε = d:  a = d, b = dσ₄.
    (c)  |∫W_f|u|²| ≤ d·(√(8π)/|G_min|)·[Ω⁻¹Σ_G(|G|²+α²)⁻²]^{1/2}·(p²+α²) for every α > 0, G = 0 included.
    (d)  If f = ρ ≥ 0 with ∫ρ = 2n, then ∫W_ρ|u|² ≥ −2n g₋, where for any t₀ > 0
         g₋ = (8π/Ω)(t₀ + Σ_{G≠0}e^{−t₀|G|²}/|G|²).

*Proof.* (a) ∫W_f N = Σh_G f_G N̄_G ≤ d‖N‖_h. Here |N_G| ≤ 1, and |G||N_G| ≤ ∫|∇N| ≤ 2∫|u||(∇+ik)u| ≤ 2p. (b) is clear, with 2xy ≤ εx² + y²/ε. (c) Let R = (T_k+α²)^{−1/2}. The Hilbert-Schmidt norm of RW_fR has square Σ_Q|W_Q|²Σ_G(|G+k|²+α²)⁻¹(|G+Q+k|²+α²)⁻¹, and by Cauchy-Schwarz the inner sum is at most Σ_G(|G+k|²+α²)⁻². The function (|ξ|²+α²)⁻² has a positive Fourier transform, so by Poisson's formula this sum is largest at k = 0. And Σ|W_Q|² = Σh_Q·h_Q|f_Q|² ≤ (8π/(Ω|G_min|²))d². (d) For 0 < t < t₀ let g_t = Σ_{G≠0}h_Ge^{−t|G|²}e^{iG·x}. Then e^{−t|G|²}/|G|² = ∫_t^{t₀}e^{−r|G|²}dr + e^{−t₀|G|²}/|G|², and Σ_{G≠0}e^{−r|G|²+iG·x} ≥ −1 because the periodic heat kernel is positive. So g_t ≥ −g₋. Integrate against ρ(y)N(x), whose integral is 2n, and let t → 0; the sum Σh_Gρ_GN̄_G converges absolutely. ∎

**Which is smaller.** At the p² that the argument needs (section 6), per crystal:

| bound of \|∫W_f\|u\|²\|, Ry | argon | fcc He | hcp He |
|---|---|---|---|
| (a), lattice sum with the minimum | 0.000811635 | 0.000873006 | 0.00185186 |
| (b), before splitting | 0.00235620 | 0.00206269 | 0.00593028 |
| (c), L² norm of W, best of eight α | 0.00384956 | 0.00270220 | 0.0129492 |

(a) is the smallest, and it is never worse than (b). (c) loses by 1/|G_min| on all long vectors. A route by Sobolev would use ‖∇W_f‖²_{L²(cell)} = 8πD(f,f), which is an identity; it needs a Sobolev constant for the cell with explicit value, which we have not derived, so it is not evaluated.

*Known from.* Duality in the Coulomb norm is standard. Gontier and Lahbabi bound the potential in L² by the Coulomb norm, as in (c), without numbers.

## 4. Levels of the self-consistent operator

Let d ≥ ‖ρ\*−s‖_h and let K satisfy T_k ≤ H\*(k) + K as forms for every k. By Lemma 3(d)

    K = Σ|V_G| + 2n g₋ + (a bound of the negative part of V_nl)                          (2)

is allowed. Nothing is assumed about the sign of s: only ρ\* ≥ 0 is used. Put S(x) = 0 for x < 0 and Δ(t) = d·S(t+K)^{1/2}.

**Theorem 4 (proved).** Let j ≥ 1 and k be given.
(a) If λ_j(H_s(k)) ≥ ℓ, then λ_j(H\*(k)) ≥ ℓ − Δ(ℓ).
(b) If λ_j(H_s(k)) ≤ m, m > −K and t is a number with t > m + Δ(t), then λ_j(H\*(k)) < t.
(c) Suppose λ_n(H\*(k)) ≤ m\* < ℓ\* ≤ λ_{n+1}(H\*(k)) for every k. Then every minimiser equals Π_k = 1(H\*(k) ≤ m\*) for almost every k. So it is unique as a state, it has exactly n pairs at every k, and ρ\* is the density of an insulator with indirect gap ≥ g = ℓ\* − m\*.

*Proof.* For normalised u ∈ 𝒟 put t_u = ⟨u,H\*u⟩. Then p² ≤ t_u + K and |⟨u,H_su⟩ − t_u| ≤ Δ(t_u).

(a) Let L be spanned by j orthonormal eigenvectors of H\*(k) for its lowest j levels. By min-max some u ∈ L has ⟨u,H_su⟩ ≥ ℓ, and t_u ≤ λ_j(H\*). If t_u ≥ ℓ we are done. If not, λ_j(H\*) ≥ t_u ≥ ℓ − Δ(t_u) ≥ ℓ − Δ(ℓ), as Δ increases.

(b) Let L be spanned by the lowest j eigenvectors of H_s(k). Some u ∈ L has t_u = max over L ≥ λ_j(H\*), and t_u ≤ m + Δ(t_u). S is concave, nondecreasing and ≥ 0 on [0,∞), so its root is concave, and F(x) = x − m − Δ(x) is convex on [−K,∞). F(−K) = −K − m < 0 and F(t) > 0, so F > 0 on all of [t,∞). As F(t_u) ≤ 0, t_u < t.

(c) Π_k has rank n at every k and is measurable, and Tr T_kΠ_k ≤ n(m\*+K), so Π ∈ 𝒦. Let ν = (m\*+ℓ\*)/2. Both states have mean trace n, so Theorem 2(a) gives ⨍Tr(H\*−ν)(Π−γ\*) ≥ 0. With Q = γ\*−Π and the blocks Q⁺⁺ ≥ 0 on the range of 1−Π, Q⁻⁻ ≤ 0 on the range of Π,

    Tr(H\*−ν)Q = Tr|H\*−ν|(Q⁺⁺ − Q⁻⁻) ≥ Tr|H\*−ν|Q² ≥ (g/2)‖Q‖²_HS.                      (3)

(Q² ≤ Q⁺⁺ − Q⁻⁻ because 0 ≤ Π+Q ≤ 1: (Π+Q)² ≤ Π+Q means Q² ≤ Q − ΠQ − QΠ, whose diagonal blocks are Q⁺⁺ and −Q⁻⁻; only these enter, as |H\*−ν| commutes with Π.) So Q = 0 almost everywhere. H\* depends on ρ\* only, hence Π is the same for all minimisers. ∎

*Cases tried.* Degenerate levels: (a) and (b) use spans, not single bands, so crossings below or above the gap do no harm. Sets of k of measure zero: a state is defined up to such a set, whereas (a), (b) and the bounds of H\* hold at every k. Rounding: our helium records bound the levels of H with v in place of V + W_s; the two differ by θ with |θ| ≤ τ, so we use ℓ − τ and m + τ. For argon the recorded bounds are for the full potential of s.

*Known from.* Gontier and Lahbabi and Bordignon et al. assume the gap of the exact operator. We did not find an estimate that derives it from an energy interval. A few searches of the web and of a paper index are no proof that there is none.

## 5. Distance of the states

Let (c) of Theorem 4 hold, γ ∈ 𝒦 with 𝓔(γ) − I ≤ w, and Q = γ − Π.

**Theorem 5 (proved).**
(a) ⨍‖γ_k−Π_k‖²_HS ≤ w/g.
(b) For measurable bounded A_k: |2⨍Tr A_k(γ_k−Π_k)| ≤ 2 sup‖A_k‖·(√(2nw/g) + w/g).
(c) If ±A_k ≤ T_k + 1 as forms, A_k symmetric, then with c = 2(ℓ\*+K+1)/g

    |2⨍Tr A_k(γ_k−Π_k)| ≤ 4√(n(m\*+K+1)·cw/2) + cw.

*Proof.* By Theorem 2(a), 2⨍Tr(H\*−ν)Q ≤ w. (a) is (3). For (b) and (c), (3) gives ⨍Tr|H\*−ν|(Q⁺⁺−Q⁻⁻) ≤ w/2 and ⨍Tr|H\*−ν|Q² ≤ w/2. Let X be the block of Q from the range of Π to that of 1−Π.
(b) The diagonal blocks give at most ‖A‖⨍Tr(Q⁺⁺−Q⁻⁻) ≤ ‖A‖w/g. The others give at most 2‖A‖√n‖X_k‖_HS, and 2⨍‖X‖²_HS ≤ ⨍‖Q‖²_HS ≤ w/g, so in mean at most ‖A‖√(2nw/g).
(c) Put M = H\*+K+1 ≥ T+1. On the spectrum of H\*, M ≤ c|H\*−ν|: above the gap (λ+K+1)/(λ−ν) is largest at ℓ\*, below it (λ+K+1)/(ν−λ) is largest at m\*, and both values are ≤ c. M commutes with Π, and A = M^{1/2}A'M^{1/2} with ‖A'‖ ≤ 1. The diagonal blocks give at most ⨍Tr M(Q⁺⁺−Q⁻⁻) ≤ cw/2. The others give at most 2‖M^{1/2}Π‖_HS‖M^{1/2}X‖_HS, with ‖M^{1/2}Π‖²_HS ≤ n(m\*+K+1) and ⨍‖M^{1/2}X‖²_HS ≤ c⨍Tr|H\*−ν|Q² ≤ cw/2. Multiply by the spin factor 2. ∎

The error of an observable is of order √w, not w. For one that commutes with H\*, X drops out and the error is of order w. The kinetic energy is not one of these.

*Known from.* (a) is the periodic form of a familiar estimate, energy excess ≥ gap × squared distance. We did not find it written for this setting; we did not search the finite-dimensional literature.

## 6. Numbers

Computed with rounding control (balls of 128 bits; lattice sums with a proved tail; for hcp helium they go to a larger |G|, because with the cutoff of the others the bound of the tail made up half of Σ|V_G|). Upper bounds are rounded up, lower bounds down. Record: [`results.json`](../experiments/minimiser_gap/results.json).

| | argon | fcc He | hcp He |
|---|---|---|---|
| n | 4 | 1 | 2 |
| w, Ry per cell | 9.93344e-9 | 1.34012e-8 | 5.04521e-8 |
| ‖ρ\*−s‖_h and ‖ρ\*−ρ‖_h ≤ √(2w) | 0.000140950 | 0.000163715 | 0.000317654 |
| Σ\|V_G\| | 38.8159 | 31.7034 | 39.5502 |
| g₋ | 0.413727 | 0.604704 | 0.864129 |
| K | 42.1257 | 32.9128 | 43.0067 |
| σ₄ | 1.63349 | 1.20397 | 2.02369 |
| Lemma 3(b): a | 0.000140950 | 0.000163715 | 0.000317654 |
| Lemma 3(b): b | 0.000230240 | 0.000197106 | 0.000642832 |
| trial operator: λ_n ≤ | 0.511917 | −0.0827530 | −0.0831625 |
| trial operator: λ_{n+1} ≥ | 0.642344 | 0.0498046 | 0.0498046 |
| **self-consistent: λ_n ≤** | 0.512728 | −0.0818809 | −0.0813121 |
| **self-consistent: λ_{n+1} ≥** | 0.641533 | 0.0489316 | 0.0479528 |
| **self-consistent: indirect gap ≥** | **0.128806** | **0.130812** | **0.129265** |
| Thm 5(a): mean of ‖P_k−γ\*_k‖²_HS ≤ | 7.71193e-8 | 1.02446e-7 | 3.90299e-7 |
| Thm 5(b): ‖A‖ ≤ 1, error ≤ | 0.00157109 | 0.000905504 | 0.00249974 |
| Thm 5(c): ±A ≤ T+1, error ≤, Ry if A = T | 0.0970980 | 0.0434039 | 0.155498 |

**What these rest on.** The two ends and the trial levels are read from `experiments/gaproute_bands/results/ar-fine-join.json` and `experiments/gaproute/results/{fcc,hcp}.json`. They were proved by running programs; here they are inputs, not proved again. For helium anyone can repeat the run from the certificates in the repository. For argon the trial file is not in the repository, so a reader must take the record on trust or make a new trial file. That V_nl ≥ 0 for argon is checked exactly from the signs of the two blocks of h.

The last row is poor: 0.097 Ry for argon, against an energy known to 10⁻⁸. Most of the loss is K, which bounds the potential from below by Σ|V_G|. A form bound of V would do better; the gap does not need it.

## 7. Direct gap without an indirect one

Let 𝒦_n = {γ ∈ 𝒦 : Tr γ_k = n for almost every k} and I_n = inf of 𝓔 over 𝒦_n. Clearly I_n ≥ I. Our trial states are in 𝒦_n.

**With a level ν(k).** Let ν be bounded and measurable, with λ_n(H_s(k)) < ν(k) < λ_{n+1}(H_s(k)) for every k. For γ ∈ 𝒦_n, ⨍Tr H_sγ_k = ⨍Tr(H_s−ν(k))γ_k + n⨍ν, and the first term is least for the projector on n levels. So the proof of Theorem A works and bounds **I_n** from below. For γ ∈ 𝒦 the step fails, by the term ⨍ν(k)(Tr γ_k − n). That is not a weakness of the proof: if sup_kλ_n(H_s) > inf_kλ_{n+1}(H_s), the inequality ⨍Tr H_sγ_k ≥ ⨍Σ_{j≤n}λ_j(H_s(k)) is false for some γ ∈ 𝒦, by the construction in (b) below.

**Theorem 6 (proved).** 𝓔 has a minimiser γ° over 𝒦_n, and all minimisers have one density ρ°. Let H° = H_{ρ°}, with levels λ°_j(k), M = sup_kλ°_n and m = inf_kλ°_{n+1}.
(a) If M ≤ m, then I_n = I, and γ° is a minimiser over 𝒦.
(b) If M > m, then I < I_n strictly.

*Proof. Existence.* As in Theorem 1. 𝒦_n is convex, and (1) with arbitrary φ shows that the limit has Tr γ_k = n almost everywhere. The density is unique for the same reason as before.

*What γ° is.* As in Theorem 2(a), ⨍Tr H°(γ−γ°) ≥ 0 for γ ∈ 𝒦_n. Compare with the projector on n lowest levels, chosen measurably: for almost every k, Tr H°γ°_k = Σ_{j≤n}λ°_j(k). Hence γ°_k is 1 on the levels below λ°_n(k) and 0 on those above it, and acts inside the eigenspace of λ°_n(k).

(a) Take ν ∈ [M,m]. For every k, γ°_k minimises Tr(H°(k)−ν)γ_k over all 0 ≤ γ_k ≤ 1, whatever the trace. Traces have the same mean, so ⨍Tr H°(γ−γ°) = ⨍Tr(H°−ν)(γ−γ°) ≥ 0 for all γ ∈ 𝒦. By (0), 𝓔(γ) ≥ 𝓔(γ°).

(b) Let η = (M−m)/3, A = {k : λ°_n(k) > M−η}, B' = {k : λ°_{n+1}(k) < m+η}. Both are nonempty and open, since the levels are continuous, so **both have positive measure; this need not be assumed**. They are disjoint: at a common k, λ°_n > M−η > m+η > λ°_{n+1}. Shrink them to sets of equal normalised measure α > 0. For k ∈ A let E be the projector on the eigenspace of λ°_n(k), and r_k = Eγ°_kE/Tr(Eγ°_kE); the trace is n minus the number of levels strictly below λ°_n(k), so it is ≥ 1. For k ∈ B' let F belong to λ°_{n+1}(k), and q_k = F(1−γ°_k)F/Tr(F(1−γ°_k)F); the trace is the number of levels ≤ λ°_{n+1}(k), minus n, so it is ≥ 1. For 0 ≤ t ≤ 1, γ^t = γ° − t·1_A r + t·1_{B'} q has values between 0 and 1, mean trace n and finite kinetic energy. By (0) with s = ρ°,

    𝓔(γ^t) − I_n = 2t[⨍1_{B'}λ°_{n+1} − ⨍1_Aλ°_n] + ½t²D(σ,σ) ≤ −2tαη + ½t²D(σ,σ),

σ being the density of 1_{B'}q − 1_Ar, D(σ,σ) < ∞. This is negative for small t > 0. ∎

*Multiplicity.* When λ°_n(k) = λ°_{n+1}(k), γ°_k may be fractional; r_k and q_k are made for that case. Touching at single k with M ≤ m is covered by (a).

**The two halves of the conjecture.**

1. *"Only I_n is bounded."* Proved in this sense: the argument with ν(k) is valid for I_n, and its key inequality is false on 𝒦 when the trial bands overlap. If M ≤ m it bounds I too, because the two are equal.
2. *"If the bands overlap on sets of positive measure, the true infimum is strictly lower."* Proved, and the condition on measure is automatic.
3. *"So no method can close it."* True for every method whose trial states have n pairs at each k: their energies are ≥ I_n, so the interval for I has width at least I_n − I > 0. **False for methods in general.** For real s with ‖s‖_h < ∞ and real μ put

       L(s,μ) = 2nμ − 2⨍Tr(H_s(k)−μ)₋ − ½‖s‖_h².

   By (0), I ≥ L(s,μ) for all s and μ. Equality holds for s = ρ\* and μ a Fermi level, **with or without a gap**: let N(t) = ⨍#{j : λ_j(H\*(k)) < t} and μ = sup{t : N(t) ≤ n}. Then N(μ) ≤ n ≤ ⨍#{j : λ_j ≤ μ}, so filling all levels below μ and a fixed fraction of those at μ gives a state in 𝒦 that minimises Tr(H\*−μ)γ_k at each k. So the minimum of ⨍Tr H\*γ_k over 𝒦 is nμ − ⨍Tr(H\*−μ)₋; by Theorem 2(a) γ\* attains it, and (0) gives I = L(ρ\*,μ). (Proved.) A certificate would need the Fermi sea's energy with an error bound for all k and trial states with a varying number of pairs. We have no such program. Near the Fermi surface the trial state jumps, so polynomials in k on fixed wedges would not do. (An estimate of ours, not a result.)

**How to tell which case holds.** Theorems 2 and 4(a), (b) hold word for word on 𝒦_n, with w_n the width of an interval for I_n and ρ° for ρ\*. So if the trial bands overlap by more than the sum of the two shifts, then M > m and I < I_n is proved; if they have an indirect gap that survives the shifts, I = I_n.

*Known from.* Ghimenti and Lewin (2008), arXiv:0803.3269, treat the full Hartree-Fock model of crystals and show that the Fermi level is empty or totally filled; we read the abstract only. We did not find Theorem 6 in two searches. Part (b) is the textbook reason why a metal has a Fermi surface.

## 8. Attack: the three weakest points

1. **Theorem 2(c) depends on how the lower end was proved, not only on its value.** We checked this by reading the proofs of Theorem A and Proposition 3, and a program cannot see it from the record. If a later lower end is proved differently, for example with part of ½‖ρ_γ−s‖_h² used up, 2(c) fails for it. The fallback is ‖ρ\*−s‖_h ≤ √(2w) + ‖ρ−s‖_h. With the recorded a and c_Kq the addition is below 10⁻⁵ in all three crystals, so the gaps would fall by less than 10⁻⁴ Ry.
2. **The inputs are records.** The argon numbers stand on one run whose trial file is not in the repository. Both crystals of helium and argon use programs by the same team, and this note adds no independent check of them.
3. **K is crude and enters everywhere.** An error in (2) would change all results of sections 4 and 5. The gaps are robust: Δ grows like √S(K), slower than √K. To halve argon's gap, the two shifts would have to be about 40 times larger. But Theorem 5(c) is nearly useless as it stands. Related: (d) of Lemma 3 uses ρ\* ≥ 0, so the same K must not be used for H_s, whose s is a trial polynomial that may be negative somewhere.

Not done: no second reader, no Lean, no Sobolev constant, no example crystal for section 7.

## References

- I. Catto, C. Le Bris, P.-L. Lions (2001), Ann. Inst. H. Poincaré Anal. Non Linéaire 18, 687–760. Not read; cited through the next one.
- É. Cancès, A. Deleurence, M. Lewin (2008), Commun. Math. Phys. 281, 129–177, arXiv:math-ph/0702071.
- M. Ghimenti, M. Lewin (2008), arXiv:0803.3269. Abstract only.
- D. Gontier, S. Lahbabi, arXiv:1507.00316. Read in part.
- Bordignon, Cancès, Dusson, Kemlin, Lainez Reyes, Stamm (2025), arXiv:2409.11769, version 2.
