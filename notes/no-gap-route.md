# Two-sided energy bounds without a gap

2 January 2027. Reduced Hartree–Fock (rHF): no exchange, no correlation, no smearing. The setting, the energy 𝓔 and its infimum E are those of (C) in [theorems.md](theorems.md#crystals); energies in Ry per primitive cell, lengths in bohr. Everything here is about that periodic model. By Lemma S there, larger periods give the same energy per cell. We use neither a minimiser nor the thermodynamic limit. rHF silicon and rHF sodium are models, not the materials.

**Answer. Yes: metals, and insulators whose bands overlap, have two-sided bounds with explicit constants, in the infinite basis and over the whole zone. No gap is assumed anywhere.**

1. **Constant cells (proved).** The energy E_L of the same model restricted to an L×L×L grid of k-points differs from E by at most explicit multiples of N/L² on either side (Theorem 1). It needs one number for the crystal: an upper bound on the curvature of V_nl in k. That number is now proved for silicon and sodium ([no-gap-curvature.md](no-gap-curvature.md)). The two ends of Theorem 1 are **11.19/L² Ry** apart for silicon and **1.40/L² Ry** for sodium (rounded up). With the lower end of Theorem 2 instead, the width is 9.67/L² and 1.06/L² **if** its count n̄ equals N; in the floats at L = 32, n̄ is 4.004 for N = 4 and 0.501 for N = ½.
2. **The expected O(h³) is false for the scheme as sketched, when the Fermi surface cuts the cells in general position.** If these cells keep occupations constant in k, or the interpolation from corners, they lose O(h) each. Where they fill a share O(h), that makes O(h²), as before (section 5).
3. **A small matrix in those cells repairs it (proved, constants computable afterwards).** Take m columns Y(k) in each cell, with m chosen at a wide step between levels somewhere *above* ν. Then only the residual of Y enters, divided by a distance that we choose. A level at ν costs nothing extra (Lemma 3). The loss in the trace is O(h⁴) with columns linear in k, O(h³) if the cells at the Fermi surface keep constant columns and have a share O(h).
4. **Floats.** At L = 8 linear columns lose about 5·10⁻⁵ Ry above and 4 to 6·10⁻⁵ below for silicon, 9·10⁻⁷ and 1.1·10⁻⁶ for sodium, over two cutoffs each. The widths of constant cells at L = 8 are 0.15 Ry and 0.019 Ry. At L = 16, at the lower cutoff only, linear columns lose under 3·10⁻⁶ and under 7·10⁻⁸, and the widths of constant cells are 0.038 and 0.0042 Ry. These are floats in finite bases, and the losses leave out the density error and the certificate of c₀.
5. **Run first: sodium with constant cells, L = 32**, width 1.0 mRy with Theorem 2, 1.4 mRy with Theorem 1 alone (estimated, under 1 CPU h). Then columns for sodium, then silicon.

**Labels.** (proved): a proof is given here or cited in the repository. (float): computed without error control. (estimated): scaled from floats or other runs. (conjectured): none is used. The float programs of this note enclose nothing; the constants C₂ have their own program, in exact fractions.

**Who read it.** One blind attack by another model (gpt-6.3-astra, effort xhigh, 2 January 2027), which was given this note with its proofs, the programs and the notes it cites, but not the shared code: [`attack.md`](../experiments/nogap_float/attack.md). It found no fault in the proofs of Theorems 1, 2, 3, Lemmas 1, 3, 4, Lemma 5 with Y supported in J, Proposition 6 and the constants of the mesh. It found false sentences around them: the widths named after the wrong theorem, intervals said to hold in a finite basis, a comparison of Theorems 1 and 2 said to hold always, missing hypotheses for Lemma 5, Theorem 3 and section 5, and wrong labels. All are repaired here. **The repairs, the free-energy proposition and the curvature proof in its present form were read only by us.**

## 1. Setting, and where each assumption enters

Λ is the lattice, Λ\* its dual, B the zone with volume |B|, ⨍ the mean over B, N the number of pairs per cell. Fibres act on ℓ²(Λ\*), with no cutoff:

H₀(k) = diag|G+k|² + v + V_nl(k),  H(k) = H₀(k) + W_σ,  V_nl(k) = P(k)hP(k)\*, P(k)_{G,a} = Ω^{−1/2}F_a(G+k)e^{−iG·r_a}.

Here v is the local potential, σ a trial density with 2N electrons and W_σ its Coulomb potential. 𝒟 = {f : Σ(1+|G|²)|f_G|² < ∞} is the form domain; it is the same for every k. Identity (1) of theorems.md, with V_nl included, reads

𝓔(γ) = 2⨍Tr H(k)γ_k − ½D(σ,σ) + ½D(ρ_γ−σ, ρ_γ−σ).  (1)

**Covariance.** Let (T_Gf)_{G'} = f_{G'+G}. Then H(k+G) = T_G H(k) T_G\*: in P(k+G) the phases differ by the factor e^{iG·r_a} of each column, which cancels since h does not couple different atoms. So a state is the same thing as a family on all of R³ with γ_{k+G} = T_Gγ_kT_G\*. A periodic function b acts as a convolution and commutes with T_G.

**Traces.** For A bounded from below with discrete spectrum, Tr(A)₋ = Σ(−λ_j)₊ = sup{−Tr Ag : 0 ≤ g ≤ 1, g of finite rank with range in 𝒟}. Hence A ≥ A' as forms on 𝒟 gives Tr(A)₋ ≤ Tr(A')₋, and Tr(·)₋ is convex.

**Mesh.** The grid Λ\*/L = {κ} is cut into simplices, the same way around every point. For k = Σt_ik_i in a simplex with corners k_i,

S(k) = Σt_i|k_i|² − |k|² = Σt_i|k_i−k|² = Σ_{i<j}t_it_j|k_i−k_j|² ≥ 0.

S_max is its maximum and ⟨S⟩ its mean. On one simplex in d dimensions the mean is Σ_{i<j}|k_i−k_j|²/((d+1)(d+2)). 𝒞 is the Wigner–Seitz cell of Λ\*/L, and ⟨|δ|²⟩ the mean of |δ|² over it.

| what | where it is used |
|---|---|
| C₂ with d²/dt²⟨f,V_nl(k+tξ)f⟩ ≤ C₂\|f\|² for all k, unit ξ, f ∈ 𝒟 | both ends. One-sided; C₂ = 0 for a local potential. Lemma 6' of [gap-route-general.md](gap-route-general.md) uses such a bound too. Proved: [silicon 2.04246, sodium 1.38603](no-gap-curvature.md), [argon 1.9124496](gap-route-projectors.md), [diamond 1.7665430](gap-route-projectors-diamond.md) |
| mesh the same around every grid point | Theorem 1, lower end, and the constant ⟨S⟩ in Theorem 2 |
| 𝒞 = −𝒞 | Theorem 1, upper end |
| states need only be measurable in k | Theorem 1, upper end |
| D ≥ 0 | dropping the last term of (1): the lower end of Theorem 2. Theorem 1 does not need it |
| crystal symmetry | nowhere in the proofs. It reduces the number of grid points to compute |
| a gap, regularity of the Fermi surface, absence of crossings | nowhere |

Put **c = 1 + C₂/2**.

**Lemma 1 (proved).** For k = Σt_ik_i: H(k) ≥ Σt_iH(k_i) − cS(k) as forms on 𝒟. For a local potential this is an equality, with c = 1.

*Proof.* This is the computation in Lemma 6', on all of 𝒟. Kinetic term: |G+k|² = Σt_i|G+k_i|² − S(k) exactly, for every G. The local part does not depend on k. φ(k) = ⟨f,V_nl(k)f⟩ − ½C₂|k|²|f|² is concave on the simplex, so ⟨f,V_nl(k)f⟩ ≥ Σt_i⟨f,V_nl(k_i)f⟩ − ½C₂S(k)|f|². ∎

The sign matters: with +S or 0 in place of −S the statement is false, and the tests check that random examples expose it.

## 2. Constant cells

Let E_L be the infimum of the same functional over states on the grid: families γ_κ, κ ∈ Λ\*/L modulo Λ\*, 0 ≤ γ_κ ≤ 1, L⁻³ΣTr γ_κ = N, with ⨍ replaced by L⁻³Σ_κ. The basis stays infinite. E_L is the energy per cell of the crystal with periodic boundary conditions on L×L×L cells.

**Theorem 1 (proved).** −2Nc·S_max ≤ E − E_L ≤ 2Nc·⟨|δ|²⟩.

*Proof, lower end.* Let γ be a state with finite energy. Let φ_κ be the hat function of κ on the mesh: piecewise linear, 1 at κ and 0 at the other grid points. So Σ_κφ_κ = 1, and ∫φ_κ = |B|/L³ because the mesh looks the same around each κ. Put

γ̃_κ = (L³/|B|) ∫_{R³} φ_κ(k) γ_k dk.

- *Admissible.* It is a mean of operators between 0 and 1. It is covariant, so it is a grid state. Its trace has the right mean: L⁻³Σ_{κ mod Λ\*}Tr γ̃_κ = |B|⁻¹∫_BΣ_κφ_κ(k)Tr γ_k dk = N; the sum over κ mod Λ\* with the integral over R³ became the sum over all κ with the integral over B.
- *Same density.* The same unfolding with Tr bγ_k, which is periodic in k, gives the same ∫bρ for every periodic b. So the local and Coulomb terms, *the nonlinear one included*, do not change.
- *Finite kinetic energy,* from |G+κ|² ≤ 2|G+k|² + 2|k−κ|² and the bounded support of φ_κ.
- *The rest.* The linear part changes by 2⨍Tr[(Σ_κφ_κ(k)H₀(κ) − H₀(k))γ_k]dk ≤ 2c⨍S(k)Tr γ_k dk ≤ 2NcS_max. Lemma 1 is applied to each eigenvector of γ_k, which lies in 𝒟 for almost every k with nonzero weight, and summed.

So E_L ≤ 𝓔(γ) + 2NcS_max. Take the infimum.

*Proof, upper end.* Let γ_κ be a grid state with finite energy and set γ_{κ+δ} = γ_κ for δ ∈ 𝒞. The translates of 𝒞 tile R³, and the family is covariant and measurable. Trace and density are the same as before. In the kinetic term the mean of |G+κ+δ|² over 𝒞 is |G+κ|² + ⟨|δ|²⟩, since the mean of δ is 0. For V_nl pair δ with −δ: the bound on the second derivative gives ½[φ(κ+δ)+φ(κ−δ)] − φ(κ) ≤ ½C₂|δ|²|f|² for φ(k) = ⟨f,V_nl(k)f⟩. Sum over eigenvectors: 𝓔 grows by at most 2c⟨|δ|²⟩·N. ∎

**Questions of the task, answered.**

- *Is a state that jumps across cell faces admissible?* Yes. (C) asks for a measurable family, and 𝓔 contains no derivative in k: −i∇+k acts on the periodic part at fixed k, where it is multiplication by G+k. The jumps make the density matrix decay slowly in space. They add no term to 𝓔; the whole cost is the one in Theorem 1.
- *Exact electron number.* On the grid fill below ν and share the remainder among the levels equal to ν. With fractions the mean is exactly N, and no gap is used. A program must do this in exact arithmetic: any occupations with exact sum L³N are allowed, and need not be optimal.
- *Nothing about the bands.* Only the mean of Tr γ_k is known, and ⨍S(k)Tr γ_k ≤ S_max·N is all that is used. So the lower end needs no count of levels and no ν.
- *Uniformity.* It is a rate L⁻² with an explicit constant for metals and insulators alike. For an insulator the rate can be much better: exponential, if the projector of the self-consistent state has a gap and the fibres are analytic in k. A gap alone does not give this. A filled band εΣ_jj⁻⁴cos(2πjx) has the grid error εζ(4)L⁻⁴.
- *Can S_max be replaced by ⟨S⟩ in Theorem 1?* Not in general. Take Λ\* = ℤ³ with the path simplices of step 1/L, L ≥ 4, p = (1,1,1)/(2L) and r = |p|. Then S_max = r² and ⟨S⟩ = 2r²/3. Take v = 0 and one column with h = −1 and |F(q)|²/Ω = g(5r² − |q−2p|²), g a smooth convex function just above the positive part, with slope between 0 and 1. Its support is so small that V_nl is diagonal; C₂ = 2 and c = 2. The levels are |q|² − (5r²−|q−2p|²)₊, up to the rounding: 2|q−p|² − 3r² in the support. The least is −3r² at q = p, and −r² on the grid. As N → 0 the Coulomb term is O(N²), so (E_L−E)/2N → 2r² = cS_max, more than c⟨S⟩ = 4r²/3.
- *Other functionals.* The density is kept exactly in both directions, so the proof holds for linear part + any functional F[ρ] of the density, if the infima are finite and F is defined on the new densities, which are the old ones. **Both problems must be posed on the same states, periodic with Λ.** Then:
  - Larger periods are another question. F = −A∫|ρ(x+a₁)−ρ(x)|dx vanishes on all our states and not on those with the period 2a₁, so Lemma S fails. For rHF it holds by convexity.
  - Functionals of more than the density are not covered: the kinetic-energy density, exact exchange and Hubbard terms with projected occupations all change under both constructions.
  - Theorem 1 compares E with E_L only. Bounding E_L from below needs its own argument, in rHF D ≥ 0.

**Proposition (free energy, proved).** Let T ≥ 0, let s be continuous and concave on [0,1] with s(0) = s(1) = 0, and 𝓕(γ) = 𝓔(γ) − 2T⨍Tr s(γ_k) on states with finite kinetic energy. Let F and F_L be its infima over the zone and over the grid, **both assumed > −∞**. Then −2Nc·S_max ≤ F − F_L ≤ 2Nc·⟨|δ|²⟩. For s(p) = −p log p − (1−p)log(1−p) the assumption holds.

*Proof.* s ≥ 0, so Tr s(γ_k) is defined, and by the assumption its mean is finite for each state with finite 𝓔 if T > 0. For T = 0 this is Theorem 1.

- *Upper end.* The state constant on the cells has the same mean entropy as the grid state, exactly. 𝓔 grows as in Theorem 1.
- *Lower end.* Take γ̃_κ from Theorem 1; dμ_κ = (L³/|B|)φ_κdk is a probability measure. γ̃_κ has finite trace. Let (u_j) be an orthonormal basis of eigenvectors, those of the kernel included. Its eigenvalues are p_j = ∫⟨u_j,γ_ku_j⟩dμ_κ. Jensen for μ_κ gives s(p_j) ≥ ∫s(⟨u_j,γ_ku_j⟩)dμ_κ. Jensen for the spectral measure of γ_k in u_j, a probability measure on [0,1], gives s(⟨u_j,γ_ku_j⟩) ≥ ⟨u_j,s(γ_k)u_j⟩. All terms are ≥ 0, so they may be summed in any order: Tr s(γ̃_κ) ≥ ∫Tr s(γ_k)dμ_κ. Tr s(γ_k) is periodic in k. Summing over κ mod Λ\* as for the trace, L⁻³Σ_κTr s(γ̃_κ) ≥ ⨍Tr s(γ_k)dk. So 𝓕_L(γ̃) ≤ 𝓕(γ) + 2NcS_max.
- *Finiteness for Fermi and Dirac.* For this s, s(p) ≤ yp + log(1+e^{−y}) for all real y. By the second Jensen step in the basis of waves, Tr s(γ_k) ≤ Σ_Gs(p_G) with p_G = (γ_k)_{GG}. Take y = |G+k|²/2T: 2T⨍Tr s(γ_k) ≤ ⨍Σ_G|G+k|²p_G + 2T sup_kΣ_Glog(1+e^{−|G+k|²/2T}), and the last sum is finite. 𝓔 contains twice ⨍Σ|G+k|²p_G, v and V_nl are bounded here, and ½D ≥ 0. So 𝓕 ≥ −2N‖v+V_nl‖ − const. The same on the grid. ∎

Concavity alone does not give finiteness: with s(x) = √x − x and occupations proportional to (1+|G|)⁻⁶ the kinetic energy is finite and the entropy is not.

**Constants of the mesh (proved, elementary; tested).** With b the cubic edge of the dual lattice divided by L: for the fcc crystal (b = 4π/aL, dual lattice bcc) cut by an obtuse superbase, ⟨S⟩ = b²/4, S_max = 5b²/16, ⟨|δ|²⟩ = 19b²/128. For the bcc crystal (dual lattice fcc) ⟨S⟩ = b²/6, S_max = b²/4, ⟨|δ|²⟩ = 3b²/32 with b = 4π/aL again.

**Theorem 2 (the computable lower end, proved).** For every σ and ν,

E ≥ 2Nν − ½D(σ,σ) − 2⨍Tr(H(k)−ν)₋ dk,
2⨍Tr(H(k)−ν)₋ dk ≤ 2L⁻³Σ_κTr(H(κ)−ν)₋ + 2c⟨S⟩·n̄,

where n̄ is the mean over the grid of n_κ, the number of levels of H(κ) strictly below ν + cS_max.

*Proof.* The first line is (1) without its last term and −Tr(H−ν)γ ≤ Tr(H−ν)₋. For the second let A = H−ν. By Lemma 1, monotonicity and convexity, Tr(A(k))₋ ≤ Σt_iTr(A(k_i) − cS(k))₋. Each level λ contributes (ν + cS − λ)₊ ≤ (ν−λ)₊ + cS·1(λ < ν + cS). So Tr(A(k))₋ ≤ Σt_i[Tr(A(k_i))₋ + cS(k)n_{k_i}]. Integrate. The hat functions have equal integrals, and ∫φ_κS is the same number for every κ, with sum ∫S. ∎

- *The sketch* had Tr(A(k))₋ ≤ Σt_iTr(A(k_i))₋ + S(k)·N(A(k) < 0). It is correct for a local potential: test with the projector on A(k) < 0. But it needs the count at every k. Theorem 2 needs counts at grid points.
- For E_L, (1) on the grid gives E_L ≥ 2Nν − ½D(σ,σ) − 2L⁻³ΣTr(H(κ)−ν)₋ . So Theorem 1 gives a second lower end with loss 2NcS_max.
- **The upper end on the grid.** For a grid state γ with mean trace N, E_L is at most the same dual value plus

  2L⁻³Σ_κ[Tr(H(κ)−ν)γ_κ + Tr(H(κ)−ν)₋] + ½D(ρ_γ−σ,ρ_γ−σ).

  The first term is ≥ 0. It is zero only if γ fills all levels below ν and none above. One occupied level of energy 1 with ν = 0 costs 2, and the density term does not see it. A certificate computes this term, or the trace Tr H(κ)γ_κ itself.
- **Which lower end is better?** At the same σ and ν, Theorem 2 if and only if n̄⟨S⟩ < N·S_max. This can fail at every L: for a large ν, or for a flat band at ν that is half filled, where N = ½ and n̄ ≥ 1. It holds for all large L if ν = ν_L tends to a ν\* such that the mean number of levels below ν\* is N and almost no k has a level at ν\*. Then n̄ → N: for almost every ε > 0 it lies, for large L, between the grid means of the counts below ν\*−ε and ν\*+ε, and both limits tend to N with ε. And ⟨S⟩ < S_max.
- **Which ν?** The ν of a filled grid maximises the dual value 2Nν − 2L⁻³ΣTr(H(κ)−ν)₋ and so the lower end of Theorem 1. It need not be the best in Theorem 2, where n̄ depends on ν too.

## 3. Tr(H(k)−ν)₋ at one k in the infinite basis

The existing tools ask for a gap at ν. Proposition 1 of the general note needs a number ν between the levels n and n+1, and the weighted residual divides by distances to ν. **The useful one is the Schur complement with a block of free size m**: the separation is asked for above the block, not at ν.

**Lemma 3 (window lemma, proved).** Let A = H − ν, let Y have m orthonormal columns in the operator domain of H, M = Y\*HY and R = (1−YY\*)HY. Suppose ⟨w,Aw⟩ ≥ c₀|w|² for all w ∈ 𝒟 orthogonal to Y, with c₀ > 0. Then

Tr(M−ν)₋ ≤ Tr(A)₋ ≤ Tr(M − ν − R\*R/c₀)₋ ≤ Tr(M−ν)₋ + ‖R‖_F²/c₀.

*Proof.* The first inequality is the variational formula with g supported on Y. For the second write f = Ya + w with w ⊥ Y:

⟨f,Af⟩ = ⟨a,(M−ν)a⟩ + 2Re⟨w,Ra⟩ + ⟨w,Aw⟩ ≥ ⟨a,(M−ν)a⟩ + c₀|w + Ra/c₀|² − |Ra|²/c₀.

So A ≥ Y(M−ν−R\*R/c₀)Y\* as forms, and monotonicity applies. For the third, (A'−B')₋ with B' ≥ 0 adds at most Tr B'. ∎

*An eigenvalue at ν is harmless.* ν enters through c₀ alone, and for a good Y c₀ is about λ_{m+1} − ν. (For a bad one it is not: H = diag(0,10), Y close to the second vector.) Levels tend to infinity, so some m and Y give c₀ of ordinary size, whatever lies at ν. A level at ν ± ε inside the window changes none of the constants. The tests put levels at ±10⁻⁴, ±10⁻⁹ and 0.

**Lemma 4 (c₀ from a level bound, proved).** If λ_{m+1}(H) ≥ β and M < β, the hypothesis holds with c₀ = β − ν − ‖R(β−M)⁻¹R\*‖, if that is positive.

*Proof.* Let w ⊥ Y be in 𝒟 and q = ⟨w,(H−β)w⟩ + ⟨R\*w,(β−M)⁻¹R\*w⟩. If q < 0, then on the span of Y and w, of dimension m+1, the form of H−β at Ya + tw is at most |t|²q after maximising over a, and negative for t = 0, a ≠ 0. So it is negative on m+1 dimensions, and λ_{m+1} < β: a contradiction. Hence ⟨w,Hw⟩ ≥ (β − ‖R(β−M)⁻¹R\*‖)|w|². ∎

**Lemma 5 (infinite basis, proved).** Let J be the finite block of Lemma 7 of the [general note](gap-route-general.md), with T = τY for a number τ, Y supported in J, m columns in place of n, and α > ν. If its matrix W at k is ≥ 0 with this α, the hypothesis of Lemma 3 holds with c₀ = α − ν. If Y is not supported in J, take in Lemma 7 any certified T on J with at most m columns. It still gives λ_{m+1} ≥ α. Lemma 4 with β = α then applies **if also M < α and the c₀ of Lemma 4 is positive**; both have to be checked.

*Proof.* Steps (1)–(3) of the proof of Lemma 7 show ⟨f,H(k)f⟩ ≥ α|f|² for every f ∈ 𝒟 with T\*f_J = 0, all waves outside J included. For Y supported in J this is f ⊥ Y. Otherwise the subspace has codimension at most m, so λ_{m+1} ≥ α. ∎

The two extra conditions can fail. For H = diag(0,2,4), ν = 0, α = 1 and Y = (√0.1, √0.9, 0), M = 1.8 > α. For H = diag(0,2) and Y = (√0.6, √0.4), M = 0.8 and R\*R = 0.96, so Lemma 4 gives 1 − 0.96/0.2 = −3.8.

**What is finite and what is not.** M and R\*R are m×m matrices, but their entries contain infinite sums. Put U = (|G+k|² + v + W_σ)Y and B = hP\*Y, so HY = U + PB and

R\*R = (HY)\*(HY) − M² = U\*U + U\*PB + B\*P\*U + B\*(P\*P)B − M².

Here (HY)\*(HY) is meant, not Y\*H²Y: the columns lie in the domain of H and need not lie in that of H². Even for Y supported in J, a certificate needs bounds for the tail of (v+W_σ)Y outside J, for the mixed sums U\*P and for the Gram matrix P\*P over all waves. None is written here; [no-gap-sodium.md](no-gap-sodium.md#4-the-bound-of-rr) has them (Lemma 3 there). Proposition 1 of the general note supplies only the projection, (1−YY\*)HY for a Y made orthonormal from given columns; it assumes a separation at ν, which we do not have.

Lemma 7 works for a whole simplex at once. What it then guarantees at each k is the threshold α − cS_max, so c₀ = α − cS_max − ν. With a c₀ near 0.3 Ry or more this is affordable from moderate L on.

## 4. Columns that follow k

**Theorem 3 (proved; constants computed afterwards).** Divide the zone into cells. On each let Y(k) have m orthonormal columns, measurable in k, with m and c₀ > 0 allowed to differ from cell to cell, and the hypothesis of Lemma 3 true at every k. Then

0 ≤ 2⨍Tr(H−ν)₋ − 2⨍Tr(M(k)−ν)₋ ≤ 2⨍‖R(k)‖_F²/c₀ dk.

‖·‖_F is the Frobenius norm. The lower end is 2Nν − ½D(σ,σ) − 2⨍Tr(M−ν)₋ − 2⨍‖R‖_F²/c₀. For the upper end take γ_k = Y(k)g(k)Y(k)\* with g measurable, 0 ≤ g ≤ 1, ⨍Tr g = N and finite mean kinetic energy; its energy is 2⨍Tr M g − ½D(σ,σ) + ½D(ρ_γ−σ,ρ_γ−σ).

*Proof.* Lemma 3 at each k, then (1). ∎

Such a g exists only if the mean of m over the zone is at least N. If ν lies below the spectrum, m = 1 satisfies the theorem everywhere and cannot hold N = 2. The kinetic energy is finite when Y is bounded as a map into 𝒟, as for finitely many cells with columns continuous up to the faces; measurable alone is not enough (one free wave whose index grows like 1/x towards a point of the zone).

What remains is a zone integral of an m×m matrix with m about 1 to 18 here. For constant Y, M(k) = Y\*H(k)Y inherits Lemma 1 with the same c. So the proof of Theorem 2 applies on a finer sub-mesh inside each cell, at the price of eigenvalues of small matrices. **M jumps from cell to cell**, so a corner on a common face counts once for each cell, with that cell's Y. (H = diag(−1,1,2), Y the first vector in one cell and the second in the next: M is −1 and 1 at the same corner.) With D running over the small simplices, w_D their shares of the zone, F_{D,i} = Tr(M_D(k_i)−ν)₋ and n_{D,i} the count below ν + c·max_DS,

2⨍Tr(M−ν)₋ ≤ 2Σ_Dw_DΣ_i¼F_{D,i} + 2cΣ_Dw_DΣ_in_{D,i}⟨t_iS⟩_D.

In three dimensions ⟨t_iS⟩_D = Σ_{a<b}|k_a−k_b|²·(1/60 if i is a or b, else 1/120); the four add up to ⟨S⟩_D. With s parts per edge the loss is about 2c⟨S⟩n̄/s², ⟨S⟩ that of the coarse mesh. The upper end takes g constant on the sub-cells, with a fraction at ν that makes N exact. For Y linear in k (after orthonormalising) one bounds the second derivative of the small matrix instead.

**Proposition 6 (orders, proved; the constants in O(·) are not computed).** Let h be the cell size. With Y the eigenvectors at the cell centre and suitable m per cell, ⨍‖R‖²/c₀ = O(h²). With Y corrected to first order in k it is O(h⁴). No assumption on the Fermi surface is needed.

*Proof.* At each k⁰ there is an m with λ_m < λ_{m+1} and λ_{m+1} > ν, since the levels tend to infinity. Differences of H(k) are bounded relative to H(k⁰) (2δ·(G+k⁰) + |δ|² and a smooth bounded term), so near k⁰ the spectral projector of the lowest m levels is smooth in k, also as a map into the operator domain. Let k_c be the centre of a cell in this neighbourhood. The span of Y(k) differs from that of the projector at k by O(h) for constant and O(h²) for first-order columns, in the norm of the operator domain. (1−YY\*)HY vanishes for the exact span, so R has the same order. By Lemma 4 c₀ stays above half of λ_{m+1}(k⁰)−ν for small h. The zone is compact, so finitely many neighbourhoods do. ∎

The density of the trial state has an error too. It enters (1) as ½D(ρ_γ−σ,ρ_γ−σ), squared.

*Where the crystal symmetry helps.* Columns can be carried to the other cells of an orbit by the symmetry operations. Nothing has to match at faces, so crossings and topology do not obstruct. For silicon the glide brings signs, as for diamond.

## 5. Does the sketch give O(h³)?

**Not in general, if the Fermi cells keep constant occupations or corner interpolation (proved by an example).** All of this section is about the trace 2⨍Tr(H−ν)₋ and its approximations. The density term, the repair of the electron number and the whole width are not in it. Take one level e(x) = v(x − th) on a cell [0,h], with ν = 0 and 0 < t < 1. The exact mean of (e)₋ is vht²/2.

- Interpolating (e)₋ from the corners gives vht/2. Loss vht(1−t)/2.
- A state with constant occupation q has mean energy vhq(½−t) against −vht²/2. With q = t, the right number of electrons in this cell, the loss is vht(1−t)/2, the same. If the number may be made up elsewhere, the best q is 0 or 1, and the loss vh·min(t,1−t)²/2.

So a Fermi cell loses an amount of order h, unless the surface runs along its faces (t near 0 or 1). **The position matters.** For the band cos(2πx), half filled, ν = 0 and cells between the points i/L: if L = 4j+2, both Fermi points halve a cell and the loss of constant occupations is (π/2)h² per spin to leading order. If 4 divides L, they are grid points and the loss is 0. For a mesh in general position the share of the Fermi cells is of order h and so is their loss: O(h²) in total, with a constant set by the Fermi surface. Frames elsewhere improve the constant, not the order. In 3D a flat Fermi surface is the same example, constant in two directions.

**Yes, with the small matrix (Theorem 3).** The occupation then may vary inside the cell. Constant columns lose O(h²) per cell, times the share O(h): O(h³). Linear columns everywhere lose O(h⁴). The share O(h) is an assumption about the volume within a distance h of the Fermi surface. It holds if the surface lies in finitely many compact Lipschitz patches; finite area alone is not enough. A certificate would not assume this. It adds up the cells it has. These orders need the zone integral of the small trace to be at least as accurate; the sub-mesh of section 4 gives h²/s² only.

**An accidental gain that one cannot use yet.** The true interpolation error is far below the guaranteed loss (table in section 6), we think because the coupling between waves cancels most of the free-electron curvature S (an interpretation, not tested). The bound pays S in full for each occupied level. The columns recover this.

## 6. Floats

Plane waves with |G+k|² ≤ cutoff, GTH-PADE pseudopotentials, rHF. Programs, inputs and versions: [`experiments/nogap_float/`](../experiments/nogap_float/README.md). Everything in this section except C₂ is (float): the basis is finite and nothing is enclosed. Energies leave out the ion-ion and G → 0 constants.

| | lattice | Ω | N | C₂ (proved) | c | width of Theorem 1 · L² | with Theorem 2 below, n̄ = N |
|---|---|---|---|---|---|---|---|
| Si (q4) | fcc, a = 10.26, two atoms | 270.01 | 4 | 2.04246 | 2.02123 | 11.19 | 9.67 |
| Na (q1) | bcc, a = 4.2906 Å | 266.51 | ½ | 1.38603 | 1.693015 | 1.40 | 1.06 |

The widths are rounded up. The runs below used the sampled maxima 2.0424493 and 1.3856280, which are below the true C₂, and a sampled ⟨|δ|²⟩ (7599/51200 in place of 19/128 for silicon, 2401/25600 in place of 3/32 for sodium). With the proved constants and the exact moment the losses in the next table change by at most 3.1·10⁻⁵ Ry at L = 4 and 10⁻⁵ from L = 8 on.

The mesh is the simplex mesh of section 2. The trial density σ is self-consistent on a grid of 8³ points for silicon and 16³ for sodium, with a smearing of 0.005 Ry used **to make σ only**; the bounds hold for any σ and contain no smearing. ν is chosen on each grid to make the dual value "grid" largest, which need not be best for the lower end of Theorem 2.

**Constant cells.** "grid" is the dual value on the grid in the finite basis; "density" is ½D(ρ_γ−σ,ρ_γ−σ); "below" is the smaller of the losses of Theorems 1 and 2. The upper end leaves out the linear excess of section 2: levels within 10⁻⁶ Ry of ν share one fraction, which costs at most 1.6·10⁻⁵ Ry for silicon and 2·10⁻⁶ for sodium.

| | cutoff, Ry | L | orbits | ν | grid | density | n̄ | below | above | lower end | upper end | width |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Si | 12 | 4 | 8 | 1.24099 | 6.337437 | 3.4e-04 | 4.188 | 0.39678 | 0.22501 | 5.94066 | 6.56279 | 0.62212 |
| Si | 12 | 8 | 29 | 1.25685 | 6.317455 | 1.4e-05 | 4.064 | 0.09628 | 0.05625 | 6.22118 | 6.37372 | 0.15254 |
| Si | 12 | 16 | 145 | 1.25564 | 6.316894 | 3.9e-05 | 4.009 | 0.02374 | 0.01406 | 6.29316 | 6.33100 | 0.03784 |
| Si | 12 | 32 | 897 | 1.25548 | 6.316860 | 3.2e-05 | 4.004 | 0.00593 | 0.00352 | 6.31093 | 6.32041 | 0.00948 |
| Si | 24 | 4 | 8 | 1.23278 | 6.277652 | 4.8e-04 | 4.188 | 0.39678 | 0.22501 | 5.88088 | 6.50314 | 0.62226 |
| Si | 24 | 8 | 29 | 1.24918 | 6.257305 | 3.1e-05 | 4.064 | 0.09628 | 0.05625 | 6.16103 | 6.31359 | 0.15256 |
| Si | 24 | 16 | 145 | 1.24918 | 6.257035 | 4.4e-05 | 4.010 | 0.02375 | 0.01406 | 6.23329 | 6.27114 | 0.03785 |
| Si | 24 | 32 | 897 | 1.25024 | 6.257103 | 4.1e-05 | 4.004 | 0.00593 | 0.00352 | 6.25118 | 6.26066 | 0.00948 |
| Na | 10 | 4 | 8 | 0.42251 | 0.344496 | 5.7e-08 | 0.766 | 0.06354 | 0.02384 | 0.28096 | 0.36833 | 0.08737 |
| Na | 10 | 8 | 29 | 0.44072 | 0.336366 | 1.3e-09 | 0.627 | 0.01328 | 0.00596 | 0.32309 | 0.34233 | 0.01924 |
| Na | 10 | 16 | 145 | 0.42715 | 0.335551 | 8.5e-11 | 0.511 | 0.00271 | 0.00149 | 0.33285 | 0.33704 | 0.00420 |
| Na | 10 | 32 | 897 | 0.42822 | 0.335553 | 1.1e-10 | 0.501 | 0.00066 | 0.00037 | 0.33489 | 0.33593 | 0.00104 |
| Na | 20 | 4 | 8 | 0.42232 | 0.344330 | 6.0e-08 | 0.766 | 0.06354 | 0.02384 | 0.28080 | 0.36817 | 0.08737 |
| Na | 20 | 8 | 29 | 0.44055 | 0.336183 | 1.2e-09 | 0.627 | 0.01328 | 0.00596 | 0.32291 | 0.34214 | 0.01924 |
| Na | 20 | 16 | 145 | 0.42694 | 0.335368 | 8.0e-11 | 0.511 | 0.00271 | 0.00149 | 0.33266 | 0.33686 | 0.00420 |
| Na | 20 | 32 | 897 | 0.42806 | 0.335370 | 9.9e-11 | 0.501 | 0.00066 | 0.00037 | 0.33471 | 0.33574 | 0.00104 |

The guaranteed losses do not depend on the cutoff, except through the count n̄. The grid energy does: at L = 32 it falls by 0.0598 Ry for silicon and by 0.00018 Ry for sodium from the lower cutoff to the higher. These are differences of two finite bases, not errors against the infinite one. For silicon the difference is six times the width at L = 32, for sodium a sixth of it.

**What the ends bound.** Let E^K be the infimum with the waves |G+k|² ≤ cutoff, a basis that moves with k. Apart from rounding:

- *The lower ends bound neither E nor E^K.* The grid energy in a finite basis is above E_L, so subtracting the loss gives no lower bound of E. And Lemma 1 compares matrices on the same waves, while E^K has other waves between the grid points.
- *The upper ends can bound E, after repair, and do not bound E^K.* A grid state in a finite basis is a grid state. Theorem 1 then gives a bound of E, if the full energy of a true trial state is enclosed, with its linear excess and density term, and the exact moment and the proved C₂ are used. But the state it makes keeps the waves of the grid point in the whole cell, and they are not those of E^K.

Examples, with Λ\* = ℤ³, L = 1, N = 1, constant σ, no V_nl, waves |G+k| < ϱ and a large A:

- *ϱ = 0.9, v = 2A cos x.* At k = 0 there is one wave, and the grid energy is 0: the lower end does not depend on A. Near k = (½,0,0) there are two, coupled by A, with a level ¼ − A. So E ≤ E^K → −∞ like A, and the lower end is above both.
- *ϱ = 1.1, v = 2A cos 2x.* At k = 0 the waves ±e₁ give the level 1 − A, and the upper end is −2A + O(1). Two coupled waves exist only for a share 0.067 of the zone (the volume common to two balls of radius 1.1 at distance 2), so E^K ≥ −0.14A. The upper end is below E^K.

The table shows the same danger. If the trial state at 24 Ry were validated, its upper end at L = 32, 6.26066, would exclude the lower end 6.31093 at 12 Ry. A certificate needs Lemma 5, or a much larger basis.

**Columns.** Loss against 2Tr(H−ν)₋ of the same finite matrix, averaged over the same k-points: a quadrature of the zone mean, in the basis of the cell centre. Most rows use 4³ points per cell; the rows with 6³ differ from them by at most 8 %. ν is fixed at the value of the finest grid above, so a wrong electron number is charged at ν. The density error is not included, and the waves are those of the cell centre. "up" is the loss of the trial state, "low" that of the lower end by Lemma 3, with c₀ from Lemma 4 with the computed level m+1. (The program uses |R(β−M)^{−½}|² in the sharper form of its proof. Where that is not positive, it takes the smallest eigenvalue on the complement of Y in the finite matrix, which is no certificate, and the saved files do not say where.) "Smallest c₀" is over the first-order windows only.

- A: constant state everywhere.
- B: constant state in the Fermi cells, first-order frames elsewhere (the sketch).
- C: first-order frames in the Fermi cells too, occupations constant.
- D: constant window in the Fermi cells, first order elsewhere.
- E: first-order window everywhere.

| | cutoff, Ry | L | points per cell | columns | smallest c₀ | Fermi cells | A up | B up | C up | D up | D low | E up | E low |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Si | 12 | 2 | 64 | 6–15 | 0.08 | 0.50 | 0.6479 | 0.4457 | 0.4208 | 0.1351 | 0.1278 | 4.0e-03 | 0.0137 |
| Si | 12 | 4 | 64 | 6–18 | 0.06 | 0.28 | 0.1236 | 0.0598 | 0.0241 | 9.6e-03 | 4.6e-03 | 3.9e-04 | 6.4e-04 |
| Si | 12 | 4 | 216 | 6–18 | 0.07 | 0.28 | 0.1224 | 0.0595 | 0.0238 | 9.2e-03 | 4.5e-03 | 4.0e-04 | 6.4e-04 |
| Si | 12 | 6 | 64 | 6–18 | 0.16 | 0.25 | 0.0496 | 0.0190 | 5.7e-03 | 3.3e-03 | 3.8e-03 | 1.6e-04 | 1.7e-04 |
| Si | 12 | 8 | 64 | 5–18 | 0.27 | 0.12 | 0.0264 | 5.8e-03 | 2.2e-03 | 1.2e-03 | 7.0e-04 | 5.0e-05 | 4.3e-05 |
| Si | 12 | 8 | 216 | 5–18 | 0.26 | 0.12 | 0.0261 | 5.8e-03 | 2.2e-03 | 1.2e-03 | 7.1e-04 | 5.1e-05 | 4.4e-05 |
| Si | 12 | 12 | 64 | 5–18 | 0.31 | 0.11 | 0.0114 | 2.1e-03 | 5.5e-04 | 3.3e-04 | 2.8e-04 | 8.3e-06 | 7.1e-06 |
| Si | 12 | 16 | 64 | 5–18 | 0.31 | 0.09 | 6.5e-03 | 1.0e-03 | 3.1e-04 | 1.3e-04 | 1.4e-04 | 2.8e-06 | 2.3e-06 |
| Si | 24 | 2 | 64 | 6–15 | 0.11 | 0.50 | 0.6538 | 0.4552 | 0.4280 | 0.1477 | 0.3012 | 4.3e-03 | 0.0149 |
| Si | 24 | 4 | 64 | 6–18 | 0.00 | 0.28 | 0.1255 | 0.0610 | 0.0250 | 0.0108 | 0.0892 | 4.0e-04 | 0.0800 |
| Si | 24 | 6 | 64 | 6–15 | 0.04 | 0.25 | 0.0503 | 0.0193 | 5.8e-03 | 3.6e-03 | 6.0e-03 | 1.7e-04 | 2.4e-04 |
| Si | 24 | 8 | 64 | 5–18 | 0.26 | 0.12 | 0.0266 | 5.8e-03 | 4.1e-03 | 1.3e-03 | 1.1e-03 | 5.4e-05 | 6.1e-05 |
| Na | 10 | 2 | 64 | 1–6 | 0.13 | 0.75 | 0.0505 | 0.0503 | 0.0503 | 1.2e-03 | 4.6e-03 | 2.5e-04 | 7.0e-04 |
| Na | 10 | 4 | 64 | 1–8 | 0.24 | 0.75 | 0.0327 | 0.0326 | 0.0319 | 1.7e-04 | 6.4e-04 | 9.9e-06 | 1.8e-05 |
| Na | 10 | 4 | 216 | 1–8 | 0.23 | 0.75 | 0.0305 | 0.0304 | 0.0298 | 1.8e-04 | 6.4e-04 | 9.8e-06 | 1.7e-05 |
| Na | 10 | 6 | 64 | 1–10 | 0.19 | 0.59 | 6.9e-03 | 6.9e-03 | 6.8e-03 | 8.0e-05 | 3.1e-04 | 3.2e-06 | 3.7e-06 |
| Na | 10 | 8 | 64 | 1–10 | 0.24 | 0.46 | 4.0e-03 | 3.9e-03 | 3.9e-03 | 3.4e-05 | 1.1e-04 | 9.0e-07 | 1.1e-06 |
| Na | 10 | 8 | 216 | 1–10 | 0.24 | 0.46 | 3.9e-03 | 3.9e-03 | 3.8e-03 | 3.5e-05 | 1.1e-04 | 8.7e-07 | 1.1e-06 |
| Na | 10 | 12 | 64 | 1–12 | 0.24 | 0.28 | 1.8e-03 | 1.8e-03 | 1.8e-03 | 1.0e-05 | 2.9e-05 | 2.0e-07 | 2.3e-07 |
| Na | 10 | 16 | 64 | 1–10 | 0.26 | 0.20 | 9.8e-04 | 9.6e-04 | 9.5e-04 | 3.9e-06 | 1.0e-05 | 5.8e-08 | 6.5e-08 |
| Na | 20 | 2 | 64 | 1–6 | 0.13 | 0.75 | 0.0505 | 0.0503 | 0.0503 | 1.2e-03 | 4.7e-03 | 2.5e-04 | 7.1e-04 |
| Na | 20 | 4 | 64 | 1–8 | 0.24 | 0.75 | 0.0327 | 0.0326 | 0.0319 | 1.7e-04 | 6.6e-04 | 9.8e-06 | 1.8e-05 |
| Na | 20 | 6 | 64 | 1–10 | 0.19 | 0.59 | 6.9e-03 | 6.9e-03 | 6.8e-03 | 8.0e-05 | 3.2e-04 | 3.2e-06 | 3.8e-06 |
| Na | 20 | 8 | 64 | 1–10 | 0.24 | 0.46 | 4.0e-03 | 3.9e-03 | 3.9e-03 | 3.4e-05 | 1.2e-04 | 8.9e-07 | 1.1e-06 |

- **B and C against D and E is the point of section 5.** For sodium the cells that meet the Fermi surface are 0.46, 0.28 and 0.20 of all at L = 8, 12 and 16. Better frames with constant occupations gain 3 %, and the window gains a factor of 100.
- **Orders.** Observed exponents from L = 8 to 16 at the lower cutoff, p in loss ∝ L⁻ᵖ:

  | | A up | B up | C up | D up | D low | E up | E low |
  |---|---|---|---|---|---|---|---|
  | expected | 2 | 2 | 2 | 3 | 3 | 4 | 4 |
  | Si | 2.0 | 2.5 | 2.8 | 3.2 | 2.4 | 4.1 | 4.2 |
  | Na | 2.0 | 2.0 | 2.0 | 3.1 | 3.5 | 4.0 | 4.1 |

  Sodium fits. For silicon E fits; B and C fall faster than expected, and D low slower. We did not find out why: few cells meet its Fermi surface, and which ones they are changes irregularly with L. From L = 4 to 8 the exponents scatter more (A for sodium 3.0, E up for silicon 2.9).
- **Lemma 4 can be far weaker than Lemma 3 allows.** Silicon, 24 Ry, L = 4: "E low" is 0.080, a hundred times the value at 12 Ry. One orbit of the 8 × 64 weighted points causes it (`results/separation-si-24-8-4.json`). There the levels m and m+1 lie 0.507 and 0.532 Ry above ν; Lemma 4 divides by about that step and gives c₀ = 5·10⁻⁴, while the best c₀ is 0.511. With the best c₀ at this point the loss would be 7.5·10⁻⁴. So a certificate should take c₀ from Lemma 5 with Y supported in J, which does not divide by the step, and use Lemma 4 only where the step is wide. The same may explain "D low" at L = 2 and 4; we did not check.
- **Small steps.** In silicon at 12 Ry the frames of B and C outside the Fermi cells lose 9.5·10⁻⁴ Ry at L = 8, more than the window everywhere. There the levels n and n+1 come close without crossing ν. The window chooses a wider step.

**How much the corner bound overpays.** Loss of the lower end split over simplices, lower cutoff. "quadrature" is the corner interpolation minus the integral, which is a trapezoidal sum over 64 parts of each simplex (negative: the interpolation is below the integral by that much). "charged" is the loss 2c⟨S⟩n̄ of Theorem 2 with each corner given a quarter; that is right for the sum, not for each simplex. A simplex counts as a Fermi simplex if the number of levels below ν changes among its points.

| | L | quadrature | of it in Fermi simplices | charged | of it in Fermi simplices | share of Fermi simplices |
|---|---|---|---|---|---|---|
| Si | 4 | −0.01918 | +0.00203 | 0.4323 | 0.1406 | 0.31 |
| Si | 8 | −0.00058 | +0.00386 | 0.0963 | 0.0173 | 0.17 |
| Na | 4 | −0.00700 | +0.00465 | 0.0649 | 0.0437 | 0.71 |
| Na | 8 | −0.00047 | +0.00305 | 0.0133 | 0.0058 | 0.40 |

## 7. Cost of a certificate

All (estimated), good to a factor of about 5. Widths leave out rounding, the error of σ and the finite J. For constant cells they are those of Theorem 2 with n̄ = N; by Theorem 1 alone they are 1.37·10⁻³ and 3.4·10⁻⁴ (sodium), 1.09·10⁻² and 1.12·10⁻³ (silicon).

| run | width, Ry per cell | points or cells | CPU |
|---|---|---|---|
| Na, constant cells, L = 32 | 1.0·10⁻³ | 897 orbits | 0.25–1 h |
| Na, constant cells, L = 64 | 2.6·10⁻⁴ | about 6 000 orbits | 2–6 h |
| Si, constant cells, L = 32 | 9.4·10⁻³ | 897 orbits | 0.25–1 h |
| Si, constant cells, L = 100 | 9.7·10⁻⁴ | about 23 000 orbits | about 6 h |
| Na, windows, L = 8, sub-mesh 64 | about 6·10⁻⁶ | 29 cells × 64³ = 7.6·10⁶ small matrices | 1–3 h |
| Si, windows, L = 8, sub-mesh 64 | 1–2·10⁻⁴ | the same | 1–3 h |

*Basis.* Constant cells: 1 CPU s per point, between the 0.27 s per cell of Lemma 7 in floats for diamond (up to 631 waves) and about 5 s verified for argon (up to 2190 waves). Windows: the sum of the two columns E, 9.4·10⁻⁵ (12 Ry) and 1.15·10⁻⁴ (24 Ry) for silicon and 2.0·10⁻⁶ for sodium, plus the sub-mesh, 9.67/512² = 3.7·10⁻⁵ and 1.06/512² = 4·10⁻⁶; small eigenproblems took about 2 min in floats for 2.8·10⁶ of them, so 5 to 6 min here, times 10 for verified arithmetic, and the corners on common faces more than once. The sub-mesh constant is that of constant columns; for linear ones it has to be derived. Programming time is not included.

The sketch's estimate for silicon, 2.2/L² Ry, was for one end and a local potential. The kinetic term of our upper end alone is 1.78/L². The guaranteed width is larger since both ends and C₂ count.

**What we would run first.** Sodium with constant cells at L = 32. One atom at the origin, so no signs under symmetry; no frames; a metal; and every step is Theorem 1, Theorem 2 and Lemmas 3–5 at one k. It needs, in this order:

1. bounds for the infinite sums of section 3;
2. Lemma 3 with Lemma 5 in ball arithmetic at each orbit, at a cutoff where its loss is well below 10⁻⁴ Ry;
3. occupations in exact fractions, the linear excess and the density term.

C₂ for sodium, the first item of an earlier version, is done. **All of this is done now**, up to L = 32: [no-gap-sodium.md](no-gap-sodium.md). There the trace and the count come from Lemma 7 of the general note at one k, and Lemma 3 is a second way; no linear excess is needed, since Tr Hγ is enclosed itself. The ν that is best for the bound of Theorem 2 as a whole lies below the one of section 6, which is best for the trace alone; at L = 8 this gains 2.5 mRy, at L = 32 nothing.

Then windows for sodium, then silicon, which adds two atoms and the signs of the glide.

**Where the work on the direct gap would help.** Less than we wrote before. A gap between the levels n and n+1 at each k does not allow m = n: it says nothing about where ν lies. For the levels d and d+1 with d(k) = 2cos k − ½, ν = 0, the gap is 1 everywhere and the mean filling is one, but where cos k < −¼ both are below ν and one column is too few. One needs λ_{n+1} > ν with a margin, and the form bound on the complement of Y. Where that is proved, m = n is allowed; elsewhere m is chosen cell by cell. Bounds on the minimiser's density would say how far σ is from it. Our bounds need neither.

## 8. What failed, and what is open

- **The O(h³) of the sketch,** section 5.
- **Frames by the count of occupied levels** lose much where n and n+1 are close, even away from ν. Choose m by the width of the step.
- **c₀ from Lemma 4** where the levels m and m+1 come close inside a cell, section 6.
- **Constant cells are not competitive for silicon.** 1 mRy needs L ≈ 100.
- **The saved floats use sampled constants.** C₂ is proved now; the sizes of the changes are in section 6.
- **No estimate of the basis error.** The floats compare within a basis of 12 or 24 Ry (10 or 20 Ry for sodium), and their two ends are no bounds of E (section 6). The change between two cutoffs is not an error estimate. Lemma 5 is the way to a lower bound in the infinite basis; for sodium it was run ([no-gap-sodium.md](no-gap-sodium.md)), for silicon not.
- **Linear columns:** the curvature bound of the small matrix is not written out.
- **Aluminium** is in the program as an input and was not run.

## 9. Searches

2 January 2027, web search in English, numbers continuing those of `notes/novelty-map.md`. We read result pages and abstracts only, not the papers, except the one described below and where another note of ours says so. We make no claim about priority.

85. Linear tetrahedron method, convexity, one-sided error. Neighbours: the method and its correction, Blöchl, Jepsen and Andersen (1994), Phys. Rev. B 49, 16223; [2203.15648](https://arxiv.org/abs/2203.15648); [2411.17162](https://arxiv.org/abs/2411.17162); [2211.12959](https://arxiv.org/abs/2211.12959). That interpolating a concave sum of occupied energies errs to one side is the idea behind the correction.
86. Variational k-sampling, averaged density matrix. Cancès et al. (2020), [1805.07144](https://arxiv.org/abs/1805.07144): rates for metals in a fixed potential, constants not computed; [a 2019 review in Frontiers in Chemistry](https://doi.org/10.3389/fchem.2019.00106).
87. Sums of negative eigenvalues over quasimomenta. [2010.02981](https://arxiv.org/abs/2010.02981), [0903.0563](https://arxiv.org/abs/0903.0563), [2403.19023](https://arxiv.org/abs/2403.19023), [0711.4925](https://arxiv.org/abs/0711.4925).
88. Twist averaging, states constant on cells of the zone. [1910.06814](https://arxiv.org/abs/1910.06814), [1606.06205](https://arxiv.org/abs/1606.06205), [1010.4992](https://arxiv.org/abs/1010.4992), [2208.08521](https://arxiv.org/abs/2208.08521).
89. Supercell and thermodynamic limit in rHF. Cancès, Deleurence and Lewin (2008), [math-ph/0702071](https://arxiv.org/abs/math-ph/0702071); Gontier and Lahbabi, [1507.00316](https://arxiv.org/abs/1507.00316) (exponential rate for insulators) and [1512.08636](https://arxiv.org/abs/1512.08636).
90. Corrections to the tetrahedron method, variational. [2103.03469](https://arxiv.org/abs/2103.03469), [2109.01196](https://arxiv.org/abs/2109.01196), Phys. Rev. B 89, 094515.

**Closest, and read: Cancès, Deleurence and Lewin (2008), Theorem 4 and its proof** (we used version 3 on arXiv). They show that the energy per cell of the rHF crystal on a torus of L³ cells tends to that of the infinite crystal, for smeared nuclei, one per cubic cell, and no nonlocal part. **Both constructions of our Theorem 1 are there.** For the upper bound of the grid energy they average the minimiser over the cell of side 2π/L at each grid point, which keeps the density. For the other direction they make a state that is constant in k on each such cell. The change of the kinetic energy tends to zero; no rate is stated. What this note adds to it: hat functions as the weights of the average, which leave only the one-sided second-order term S; an explicit constant times L⁻² at both ends; and the nonlocal part, through C₂.

We did not see a guaranteed bound with computed constants in the results above, which says little, since we read excerpts of the others.

## Sources

- Setting, identity (1), Lemma S: [theorems.md](theorems.md). Lemmas 6' and 7, Proposition 1: [gap-route-general.md](gap-route-general.md). C₂: [silicon and sodium](no-gap-curvature.md), [argon](gap-route-projectors.md), [diamond](gap-route-projectors-diamond.md).
- E. Cancès, A. Deleurence, M. Lewin, *A new approach to the modelling of local defects in crystals: the reduced Hartree-Fock case*, Commun. Math. Phys. 281, 129–177 (2008), [math-ph/0702071](https://arxiv.org/abs/math-ph/0702071).
- Pseudopotentials and lattice constants: [`experiments/nogap_float/README.md`](../experiments/nogap_float/README.md).
- Tests: `tests/test_nogap_float.py`; the examples and counterexamples of this note: `tests/test_nogap_examples.py`; C₂: `tests/test_nogap_curvature.py`.
