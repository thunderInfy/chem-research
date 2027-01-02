| Statement | Verdict | One line of reason |
|---|---|---|
| §0 state class, finite terms, operators | HOLDS | On the closed 3D zone the kinetic estimate, a common form domain and compact embedding suffice. Use density and potential Fourier conventions separately. |
| Lemma 1 of `gap-route.md` and (0) | HOLDS | Completing the square gives the stated spin and volume factors, including for finite-energy form traces. |
| Lemma 2 of `gap-route.md` | HOLDS | Compress the positive spectral subspace of β−H and interpret the squared operator as a Gram matrix. |
| Earlier symmetry Lemma 3 | HOLDS | The phase on a shift is the quotient of the phases on its two indices. The whole nonlocal block must transform covariantly. |
| Earlier Theorems A, B and general Propositions 1, 3 as used | HOLDS | The lower estimate is uniform in the state before the infimum, and the upper estimate is realised as a bound on a particular projector's energy. |
| Theorem 1 | HOLDS | The mean high-frequency tail goes to zero uniformly. No charge is lost and the midpoint fixes the density. |
| Theorem 2(a,b) | HOLDS | One-sided differentiation on a feasible segment gives the variational inequality and the factor 2. |
| Theorem 2(c) and its application to these certificates | HOLDS | The specified affine lower bound suffices. The cited proofs give exactly that type of bound, conditional on the certificate inputs. |
| §8.1 categorical claim of failure for a different proof | FALSE | Using part of the square can remove the guarantee, but need not invalidate the conclusion. |
| §8.1 fallback and size of its cost | HOLDS | Triangle inequality for the particular upper trial state. The largest gap loss is about 0.00006083 Ry or less. |
| Lemma 3(a,b) | HOLDS | The covariant gradient controls the Fourier coefficients of the orbital density. The zero-distance case is trivial. |
| Lemma 3(c) | HOLDS | A Hilbert–Schmidt estimate and the positive Gaussian representation give the shifted lattice maximum at zero. |
| Lemma 3(d) and (2) | HOLDS | Heat-kernel positivity gives the lower bound for a positive density. The nonlocal contribution requires a separate lower bound. |
| §6 prose describing the sign of the potential bound | FALSE | The lower bound for the local ionic potential is minus the absolute sum. Equation (2) and the code use the right sign. |
| Theorem 4(a,b) | HOLDS | Use different low spectral subspaces in the two directions. Convexity excludes a later return below zero in (b). |
| Theorem 4(c), including “at every k” | HOLDS AFTER REPAIR | Uniqueness holds modulo null sets. The spectral representative has rank n everywhere. |
| Theorem 5(a,b) | HOLDS | The midpoint of the indirect gap controls the diagonal defects and the squared Hilbert–Schmidt norm. |
| Theorem 5(c) | HOLDS AFTER REPAIR | Require measurable forms and interpret the trace as a form trace. The constant then works. |
| §5 order of observable errors | HOLDS AFTER REPAIR | These are worst-case upper orders. Commutation of the kinetic energy depends on the model. |
| §6 and §3 numerical bounds conditional on inputs | HOLDS | Independent outward enclosures support all 63 entries of `results.json`, including all three gaps. |
| Original energy and trial-band certifications themselves | NOT DECIDED | These are inputs. The supplied records do not permit an independent reconstruction of the underlying operators and trials. |
| §7 variable separator | HOLDS | It gives the fixed-trace linear minimum. Trial overlap invalidates that minimum on the mean-trace class. |
| Theorem 6, existence and both implications | HOLDS | The test uses the **restricted** self-consistent operator. At equality a common separator still works. The proof needs an a.e. convention. |
| §7 transfer of signs by level bounds | HOLDS | Use the correct one-sided estimates at the two extrema and a density bound for the restricted problem. |
| Dual bound L and attainment | HOLDS | The strict and non-strict counting functions bracket n. A fractional filling gives the linear minimum. |
| §7 impossibility for fixed-trace trial energies | HOLDS | An upper endpoint bounding such a trial energy is at least the restricted infimum. |
| §7 rejection of “no method” in general | HOLDS | Dual equality is variational. An explicit overlapping example below also has an exactly computable zero-width interval. |

## Faults, repairs and scope

The main numerical conclusion survives. Conditional on the recorded certificates and the model inputs specified below, the three published lower bounds **0.128806, 0.130812 and 0.129265 Ry** are safe. They are indirect gaps. Each gives a unique periodic one-particle state in the specified class, modulo equality almost everywhere.

The attacked note has no separate Lemma 2. I use the numbering of the earlier local note for Lemmas 1 and 2, and check its symmetry Lemma 3 as well as the new form Lemma 3.

### 1. What can fail in Theorem 2(c)

§8.1 says “If a later lower end is proved differently, for example with part of ½‖ρ_γ−s‖_h² used up, 2(c) fails for it.”

This is too strong. Take s = ρ\*. The affine part in (0) has minimum I. One can include half the remaining square in the quantity bounded below by I, and the distance conclusion still holds, even at zero width. More generally the same lower number may have several proofs. Conversely, take an exact interval [I,I] and add a nonzero real cosine to ρ\* to obtain s. The interval remains exact and the claimed zero distance is false. This also works with a sufficiently narrow positive width.

Replace “fails for it” by “does not follow from that proof alone”. If a fraction θ < 1 of the square is spent and the rest is preserved uniformly, the conclusion is ‖ρ\*−s‖²_h ≤ 2w/(1−θ). The original theorem gives a sufficient condition. Only its evaluation at a minimiser is logically needed. For (b) and the fallback one must know 𝓔(P) ≤ upper for the specified P, which Theorem B supplies. No change to the published numbers.

### 2. Sign in §6

“Most of the loss is K, which bounds the potential from below by Σ|V_G|.”

For V(x) = cos(G·x) that sum is 1 and the minimum is −1. Write V ≥ −Σ|V_G| and V + W_{ρ\*} + V_nl ≥ −K as forms. No change to the calculation.

### 3. Representatives in Theorems 4 and 6

Theorem 4(c) says “So it is unique as a state, it has exactly n pairs at every k, and ρ\* is the density of an insulator with indirect gap ≥ g = ℓ\* − m\*.”

Theorem 6(a)'s proof says “For every k, γ°_k minimises Tr(H°(k)−ν)γ_k over all 0 ≤ γ_k ≤ 1, whatever the trace.”

Change the projector at a single k to zero in the gapped case. All mean quantities and the state as an equivalence class are unchanged. Its new representative has trace zero there and misses strictly negative shifted levels for a separator in the gap. Even trace n can be retained by occupying an excited level instead. As the note itself recognises after Theorem 4, the canonical projector has rank n everywhere and every minimiser agrees with it **a.e.** In Theorem 6 use “almost every k” or first replace the exceptional fibres by a measurable lowest-n projector. Do this also before taking the quotients in (b), with F there the **whole spectral projection** at the indicated eigenvalue. Theorem 6's statement already uses a.e. trace. The levels of the continuous operator family really are bounded at every k. No numerical effect.

### 4. Measurability and form traces

Theorem 5(c) says “If ±A_k ≤ T_k + 1 as forms, A_k symmetric, then with c = 2(ℓ\*+K+1)/g” followed by the expectation bound. Unlike (b) it omits measurability. Take two fixed plane waves as the lowest two levels −2, −1, n = 1, as in the construction below. Replace the lower by the upper in γ. For a nonmeasurable subset E of the zone take A_k equal to its indicator times the upper wave's projection. The form inequalities hold and the integrand is the nonmeasurable indicator.

Ask that the symmetric forms on the common domain have measurable matrix entries there, sufficient on a countable form core by domination. Use the form pairing with the state. Even for A = T a rank-one state can be supported on a vector in D(T^{1/2}) outside D(T), so the ordinary operator product need not define the written trace. This convention applies throughout. The numerical application to T is measurable.

The same tacit measurability convention is needed in the generic version of Proposition 3 of `gap-route-general.md` (“Let Ṽ(k) be self-adjoint with ‖V_nl(k) − Ṽ(k)‖ ≤ e at every k”). An arbitrary such family could add a nonmeasurable bounded scalar times the identity. The piecewise polynomials actually used are measurable. Its per-state estimate is valid.

### 5. Observable orders

“The error of an observable is of order √w, not w. For one that commutes with H\*, X drops out and the error is of order w. The kinetic energy is not one of these.”

Read the rates as upper bounds with other constants fixed. The identity has zero error. In the fixed two-wave diagonal example T commutes with H\*. Say that T need not commute and use the general bound unless commutation is known. The square root can be necessary. Rotate the occupied wave into the other by angle θ. The linear energy excess and the Hartree correction are O(θ²), while the expectation of the symmetric off-diagonal exchange of the two waves changes linearly in θ. No numerical effect.

### 6. Scope of the method claim

§7 says “True for every method whose trial states have n pairs at each k: their energies are ≥ I_n, so the interval for I has width at least I_n − I > 0.” Read this with the explicit proviso that the upper end bounds one of those energies. This is how the note uses the argument. A method that also has an independent upper bound can take the smaller value. No numerical effect.

The authors label “Near the Fermi surface the trial state jumps, so polynomials in k on fixed wedges would not do” as an estimate. A jump precludes uniform approximation by continuous functions across it. It does not preclude energy convergence of polynomial positive contractions. In the overlapping example below take Bernstein polynomials p_j of the first occupation step on [−½,½] and use 1−p_j(−x) for the other occupation. These values lie in [0,1], the mean trace is exactly one by reflection, and convergence off the two step points gives energy convergence by domination. Fixed-rank polynomial frames are a different restriction.

### 7. Reproducibility of inputs

“The two ends and the trial levels are read from `experiments/gaproute_bands/results/ar-fine-join.json` and `experiments/gaproute/results/{fcc,hcp}.json`. They were proved by running programs; here they are inputs, not proved again.”

That qualification matters. The three records plus the two earlier notes omit the full He local parameters, the hcp lengths and the numerical Ar projector blocks. The helium records give rounded summaries of the intermediate bounds. They cannot by themselves attest to the precise lower-bound proof, the original τ enclosures or the actual trial states. Supply the full model table and exact certificate data to make that check independent. I found no contradictory hard-coded model value in the supplied material. The copies also have a different directory layout from the script's original one. For this layout `RECORDS = HERE.parent` would have to become `HERE / "experiments"`. None of this changes a conditional bound.

## Mathematical checks

I read the statement sections separately on the first pass. The extracts also exposed some adjacent proof text, including the short proof of Theorem 2. The dual statement and its proof also share a paragraph. The mathematical reading was therefore only partly blind. The numerical withholding order was preserved. The following are my derivations and the points where implicit conventions matter.

### Setting, finiteness and the square

Take B as the compact Brillouin polytope with normalised Lebesgue measure. It has full support, no atoms and bounded k. Continuity in (P2) on this zone gives a uniform norm bound and the fixed number of columns bounds the rank. Use weakly measurable operator fields modulo null sets. A Bloch-diagonal field commutes with lattice translations, which act by scalar phases on each fibre. The density is periodic. Existence and uniqueness here say nothing about enlarging the class to nonperiodic states, changing the cell constraint or allowing independent spin occupations.

Use the normalised waves Ω^{-1/2} exp(iG·x). The density coefficient f_G is a cell integral. A potential coefficient V_G is a **series coefficient**, the cell integral divided by Ω, as fixed by the matrix element in the earlier note. Thus (W_f)_G = h_G f_G for G ≠ 0 and (W_f)_0 = 0. With two integral-normalised coefficients the written pairing would be off by Ω. In Ry the kinetic symbol is |G+k|², the Coulomb multiplier is 8π/(Ω|G|²), and two electrons occupy a fully occupied orbital.

The finite mean trace gives trace class a.e. For a positive trace-class fibre use the columns u_i = γ_k^{1/2}e_i. The density is 2 times the mean of Σ_i |u_i|². Square roots are measurable by polynomial approximation. Tonelli gives a positive L¹ density of mass 2n and the stated matrix formula. For each shift the absolute sum of matrix entries in mean is ≤ n by positivity and Cauchy–Schwarz. Weight the two sides of the shift separately by |G'+k| and |G'+G+k|. Each contributes at most √(nt) before spin. Hence

    |ρ_G| ≤ 2n,       |G| |ρ_G| ≤ 4√(nt),       D(ρ,ρ) ≤ 16nt σ₄.

The fourth-power sum converges in three dimensions. Bounded potentials have absolutely integrable state pairings. Outside 𝒦 an infinite kinetic energy cannot be cancelled by the bounded linear potentials or the nonnegative Hartree term. Such states may be assigned +∞. No subtraction of infinite energies is needed.

For general finite Coulomb norm, W_f ∈ H¹ with ‖∇W_f‖²₂ = 8πD(f,f) by Parseval. The notation ∫W_f g for abstract finite-norm data means the dual pairing. For states it is an ordinary integral as well. Indeed Σ_i averaged ‖u_i‖²_{H¹} is finite by bounded k, so the density is in L³ by periodic H¹ embedding. Alternatively first use finitely many Fourier modes of W_f and pass to the limit by Lemma 3(b) applied to the tail, summing over columns and integrating. The error is bounded by a constant times the tail norm times √(nt). Absolute convergence of the Coulomb pairing follows from Cauchy–Schwarz. This justifies

    2⨍Tr W_f γ = D(f,ρ_γ),
    𝓔(γ) = 2⨍Tr H_s γ − ½‖s‖²_h + ½‖ρ_γ−s‖²_h.                 (0)

For a semibounded H the trace means the sum of its form on the columns, equivalently shift H up to a positive operator, take the positive trace, then remove the finite shift times the trace. Spectral truncation and monotone convergence justify weighted positive trace inequalities below. The spin factor in the derivative is exactly the one multiplying the kinetic trace.

### Earlier lemmas and the strength of the lower certificate

With a rounded v, (0) gains ∫θρ of magnitude ≤ 2nτ when H uses v. With approximate projectors the additional absolute error is ≤ 2e⨍Tr γ = 2ne. Both estimates apply to each γ. The operator level error for the projector approximation is at most e by min–max. Thus the shifted approximate operator in the Ar residual proof can use β=β′−ν−e. The level certificate itself uses the exact projectors. The earlier symmetry Lemma 3 follows by the unitary (Wu)_{GT} = χ(G)u_G. Metric preservation and χ(G−G') = χ(G) conj(χ(G')) conjugate the operator and give the same phase on the shifted density. The nonlocal extension needs covariance of the whole block, which follows for the stated identical radial channels summed over magnetic indices by orthogonality of their rotation matrix. A single p column need not be invariant.

For earlier Lemma 2 write A = β−H, D = Y†AY > 0. There are exactly n positive eigenvalues Λ of A by min–max and the hypothesis on λ_{n+1}. If X is the square matrix of positive-space coordinates of Y, then

    D ≤ X†ΛX,      (AY)†(AY) ≥ X†Λ²X.

Thus X is invertible. Invert the first inequality and take the trace against positive matrices in succession to get Tr D^{-1}(AY)†(AY) ≥ Tr Λ. Splitting AY along Y and its complement gives Tr D plus the stated residual trace, hence the claimed lower sum of levels. Only Y ∈ Dom H columnwise is needed. The symbol Y†H²Y means (HY)†(HY).

For the shifted operator subtract a constant ν. With S₀ = U†U = 1+F, Y = U S₀^{-1/2}, the Ritz compression is ≤ −μ/(1+ε), and the next eigenvalue is ≥ β > 0. Every positive contraction has shifted trace at least the sum of the n negative levels, irrespective of its fibre trace. The Gram correction in Tr S₀^{-1}M_ν costs at most m̄‖F‖²_F/(1−ε) since S₀^{-1} = 1−F+F S₀^{-1}F. The residual of Y is (1−YY†)(HU−UX)S₀^{-1/2} for any X, of squared norm at most ‖HU−UX‖²_F/(1−ε). Put δ = β+μ/(1+ε). Restoring 2nν and taking means proves, **before minimisation**,

    2⨍Tr H_s γ − ½‖s‖²_h ≥ B₀ − 2m̄q/(1−ε) − 2R/[δ(1−ε)] − 2n(τ+e).

Here B₀ includes the constant shift and H_s on the left is exact. Use ν=e=0 for He. On the other side P=YY† differs from U(1−F)U† by a positive matrix of trace ‖F‖²_F. A density shift has norm one before spin, so the mean density error is ≤ 2q per coefficient and ≤ 2c_K q in Coulomb norm on the finite support. Thus the upper bound controls 𝓔(P) and ‖ρ_P−s‖_h ≤ a+2c_Kq. No use of the square in the lower end is required. The bare infimum comparison of Proposition 3 alone would be insufficient. Its proof supplies the stronger calculation.

### Theorems 1 and 2

Lemma 3(b) below, with any small relative constant, gives closed semibounded forms on the common periodic H¹ domain 𝒟. In particular H_f ≥ T_k/2−C uniformly. The weighted sequence embedding into ℓ² is compact. The kinetic form difference is bounded by 2|δk|p+|δk|² on unit vectors, plus the norm change of V_nl for the full form. Uniform coercivity after shifting gives norm continuity of the shifted resolvents by subtracting the two form equations. Min–max gives continuous ordered levels and comparison with T_k/2−C gives a uniform finite level count below any fixed threshold. Spectral projections at measurable thresholds are measurable by approximating the scalar indicators with bounded continuous cutoffs, including an equality by a difference of projections. Where part of an eigenspace is needed, project the fixed countable basis and apply Gram–Schmidt, taking the first surviving vector at each step. These measurable tests avoid any continuous-eigenvector assumption.

A fixed n-wave projector gives a finite upper trial. The energy is ≥ 2t−2n(Σ|V_G|+sup‖V_nl‖), so a minimising sequence has t ≤ C. Take a weak-star subsequence against L¹ of trace-class tests (separable), or take a diagonal weak-star subsequence of its bounded matrix entries. Countably many rational vector tests give a positive contraction limit a.e. For R large the mean trace outside |G| ≤ R is ≤ 4C/R², also for the limit by finite partial sums. Thus the trace integrals converge against every bounded measurable weight. The shifted entry sum outside the two cutoffs is at most 2√(4nC/R²) before spin by Cauchy–Schwarz. Hence each density coefficient converges. The kinetic and Coulomb terms are lower semicontinuous by nonnegative partial sums, the local term converges by absolute summability, and the continuous uniformly finite-rank nonlocal field is an integrable trace-class test. The limit attains I. The midpoint of two minimisers has energy I−D(ρ₁−ρ₂,ρ₁−ρ₂)/8. All nonconstant coefficients agree, and the constant is fixed by the mean trace.

Set Q=γ−γ\*. On the feasible segment the energy excess is

    2t ⨍Tr H* Q + t² ‖ρ_γ−ρ*‖²_h/2       (0 ≤ t ≤ 1).

Divide by t and take the right limit to get the nonnegative linear term. At t=1 this proves Theorem 2(a,b). An independent check uses the exact convexity deficit. The energy on that segment equals (1−t)I + t𝓔(γ) − t(1−t)‖ρ_γ−ρ\*‖²_h/2. It is ≥ I. Cancel t and let t decrease to zero to recover (b), and subtract the square to recover (a). Insert γ\* in (0) and use the certified affine lower bound for (c). The single-mode consequence is |ρ\*_G−s_G| ≤ |G|√(wΩ/(4π)) for G ≠ 0. The norm ignores the mean and does not control pointwise density errors.

### Lemma 3 and K

For N=|u|², ∫N=1, ‖∇N‖₁ ≤ 2‖u‖₂‖(∇+ik)u‖₂ = 2p since the added imaginary term drops out of the real part. Consequently |N_G| ≤ min(1,2p/|G|). Coulomb Cauchy–Schwarz gives the absolute bound d√S(p²), then S(x) ≤ 4xσ₄ and Young's inequality gives εp² + d²σ₄/ε. Set ε=d for d>0. For d=0 the form vanishes without division.

For (c) put R=(T_k+α²)^{-1/2}. The squared Hilbert–Schmidt norm of RW_fR is the sum over Q of |(W_f)_Q|² times the autocorrelation at Q of the sequence (|G+k|²+α²)^{-1}. Each autocorrelation is bounded by its zero-shift value. Write (y+α²)^{-2} as the integral of t exp(−t(y+α²)) for t>0. Poisson summation on each Gaussian gives a sum with positive weights times phases in k, maximal at zero. This also justifies the Poisson step without a smooth cutoff argument. The sum of squared potential coefficients is ≤ 8πd²/(Ω|G_min|²). Apply the resulting norm estimate to R^{-1}u, whose squared norm is p²+α². The zero vector belongs in the resolvent sum.

For (d) regularise the mean-zero kernel by exp(−t|G|²). Split the multiplier exp(−t|G|²)/|G|² at t₀. The integral from t to t₀ has Fourier sum ≥ −(t₀−t) because the full heat kernel is nonnegative and its zero term is 1. Bound the remainder below by minus its absolute sum. Integration against ρ(y)N(x) now costs exactly 2n. The limit t↓0 is justified by absolute convergence of Σ h_G|ρ_G N_G|. This covers every density in 𝒦, even when the fibre particle count is unbounded in k. It gives no such estimate for arbitrary signed s. For example a multiple of a cosine with negative sign can make the expectation arbitrarily negative against a fixed orbital with a positive cosine moment, even at fixed mean.

Use V ≥ −Σ|V_G| and, for indefinite h, a uniform bound such as sup_k ‖P(k) h₋ P(k)†‖ on the negative contribution. The positive part can be dropped in a lower bound. This proves T_k ≤ H\*(k)+K. Only the true nonnegative density is used. The asymptotic robustness comment follows also from S(x)/x → 0 by dominated convergence with majorant 4h_G/|G|². For Ar the trial gap is about 0.130429 and the two losses sum to 0.001623, so halving the final gap takes about 41 times this sum at fixed trial levels.

### Theorem 4

For a unit form vector let x=⟨H\*⟩. Then x≥−K and |⟨H_s⟩−x| ≤ Δ(x). On the unit sphere of the span of the first j eigenvectors of H\*, the maximum of the H_s form is at least λ_j(H_s) by min–max. At a maximiser, x ≤ λ_j(H\*). If x < ℓ then ℓ ≤ x+Δ(x) ≤ x+Δ(ℓ), giving (a). For x ≥ ℓ the conclusion is immediate.

For (b) take the first j eigenvectors of H_s instead. The maximum x of the H\* form on this finite-dimensional unit sphere is at least λ_j(H\*) and satisfies x ≤ m+Δ(x). This alone would not justify substituting m into Δ. On [−K,∞), S evaluated at x+K is nonnegative, nondecreasing and concave by summation of capped affine functions, with locally uniform convergence by the fourth-power bound. Its square root is concave too. Thus F(x)=x−m−Δ(x) is convex. F(−K)<0. If x≥t with F(x)≤0, convexity on [−K,x] forces F(t)≤0, contradicting the strict test. So λ_j(H\*)<t. No iteration limit or first crossing is assumed. Large t work by the O(√(t+K)) estimate. The extension of S to negative arguments need not be concave across zero. Neither proof uses such concavity. These arguments work at each k, including internal degeneracies.

For (c), Π is a measurable rank-n projector and Tr T_kΠ_k ≤ n(m\*+K). At ν=(m\*+ℓ\*)/2 and Q=γ−Π write B=Q⁺⁺−Q⁻⁻, with + the complement of Π. The positive-contraction inequality (Π+Q)² ≤ Π+Q yields Q² ≤ B. The off-diagonal terms cancel in Q−ΠQ−QΠ. Thus

    Tr(H*−ν)Q = Tr |H*−ν| B ≥ Tr |H*−ν| Q² ≥ (g/2) ‖Q‖²_HS.       (3)

Apply this in the spectral basis, increasing the cutoffs on the positive sums. With γ a minimiser the mean left side is ≤ 0 by comparison to Π in Theorem 2(a). Hence Q=0 a.e. The common density fixes the operator and therefore the same Π for all minimisers. This uses a uniform indirect gap. A zero of a density of states or positive direct gaps alone do not supply (3) with a uniform g>0 and one ν.

### Theorem 5

For arbitrary γ of excess ≤w, the mean of the first expression in (3) is ≤w/2 by Theorem 2(a) and equality of the mean traces. This gives (a) and ⨍Tr B ≤ w/g. Put X=(1−Π)QΠ. Its rank is ≤ n and 2⨍‖X‖²_HS ≤ w/g. The diagonal error against a bounded A is at most sup‖A‖ w/g before spin. The two cross terms cost at most 2 sup‖A‖ √(n⨍‖X‖²_HS). This proves (b).

For (c) set M=H\*+K+1 ≥ T+1. On either spectral half M ≤ c|H\*−ν|. The ratios (λ+K+1)/|λ−ν| increase up to m\* on the lower half and decrease from ℓ\* on the upper half since ν+K+1>0. The larger endpoint bound is c=2(ℓ\*+K+1)/g. Domination gives the form representation A=M^{1/2}A'M^{1/2} with A' a symmetric contraction. The diagonal cost before spin is ≤ cw/2. The cross terms cost at most twice the product of the root mean squares of ‖M^{1/2}Π‖_HS and ‖M^{1/2}X‖_HS. The squares are bounded in mean by n(m\*+K+1) and cw/2, respectively, since XX† ≤ (Q²)⁺⁺. Multiplying by 2 gives exactly the displayed bound. Commutation with the spectral splitting removes both cross terms.

### Theorem 6, direct gaps and the two operators

For a fixed fibre trace n the minimum of the linear form is the sum of the first n levels. Subtract λ_n, fully occupy negative shifted levels, leave positive ones empty, and use the remaining trace in the zero space. Equality forces these blocks by positivity of γ and 1−γ, which also kills couplings to fully filled or empty modes. A measurable ν(k) in a direct gap works for this minimisation. The fibre constraint restores the shift as n⨍ν. With only the mean trace, the extra term is ⨍ν(k)(Tr γ_k−n), which need not vanish unless ν is constant or there is further information. To use the quantitative frame version of Theorem A one still needs its Ritz, residual and separation bounds, or their pointwise integrated versions. An arbitrary measurable separator need not give a uniform margin. A continuous midpoint does for a continuous positive direct gap on compact B.

The compactness argument of Theorem 1 applies to 𝒦_n because the weighted trace limits against arbitrary bounded φ preserve Tr γ_k=n a.e. Restricted segment differentiation and comparison with a measurable lowest-n projector force equality in the fibre minimum a.e. The comparator has bounded kinetic trace by the uniform level bound and (2). Thus every restricted minimiser has the filling just described for the same H°. If M≤m, any common ν in [M,m] makes these occupations linear minimisers over *all* positive contractions, even at a tie. The mean trace cancels ν, so (0) at ρ° proves global minimality.

If M>m put η=(M−m)/3. Continuity and full support give positive measure to the disjoint sets λ°_n>M−η and λ°_{n+1}<m+η. Trim both to equal measure α>0 and remove exceptional fibres. In the first set the λ°_n block of γ° has trace n minus the count strictly below it, at least 1. In the second the λ°_{n+1} block of 1−γ° has trace the count at or below that level minus n, at least 1. Divide each **block** by its trace to get r and q. They are measurable, commute with the relevant occupation blocks and are dominated by γ° and 1−γ° there. Their kinetic traces are uniformly bounded by the level bounds plus K. Moving t r out and t q in for 0≤t≤1 is feasible, with finite Coulomb norm for the signed change σ per unit t. The energy change is at most

    −2tαη + t²D(σ,σ)/2.

This is strictly negative for small t, independently of uniqueness and multiplicity. With a trial H_s the same move starting from a lowest-n projector disproves the unrestricted linear inequality when trial bands overlap. Use H_s ≥ T/2−C for that move. Trial overlap by itself does not settle the nonlinear problem. For example in a two-site analogue with identity density interaction, two equal-weight k points and n=1, prescribe H°=diag(−1,6), diag(−6,1). Occupying site one gives ρ°=(2,0). Subtract diag(ρ°) to define the bare matrices. There is a common gap, so I=I_n. The signed trial s=(4,−2) shifts both matrices by diag(2,−2). Now the trial top is 1 and the trial bottom is −1.

For the sign test let A_s=max λ_n(H_s) and B_s=min λ_{n+1}(H_s). To prove overlap, lower-bound M by A_s−Δ(A_s) at a maximising k and upper-bound m by a strict supersolution at B_s at a minimising k. To prove separation, upper-bound M at A_s uniformly and lower-bound m by B_s−Δ(B_s) uniformly. Use a padded input above −K if necessary for (b), and a certified distance to **ρ°**, including the hypothesis of 2(c) if that is the source of d. A certified upper bound on A_s and lower bound on B_s alone cannot prove overlap.

### Duality, filling and examples within (P1)–(P2)

Write X₋ = max(−X,0). The negative spectrum of H_s−μ has uniformly bounded rank for each fixed s, μ. For every positive contraction the shifted form trace is ≥ −Tr(H_s−μ)₋, giving

    I ≥ L(s,μ) = 2nμ − 2⨍Tr(H_s−μ)₋ − ½‖s‖²_h.

For H\*, N(t) with strict inequality is nondecreasing and left-continuous by monotone convergence. It vanishes far below and exceeds n far above by the uniform bound on λ_{n+1}. At μ=sup{t : N(t)≤n}, the left value is ≤n and the right limit, the mean count ≤μ, is ≥n by bounded convergence on a compact energy window. Fill all levels below μ and use (n−N(μ)) divided by the mean multiplicity at μ on the equality space, or zero when this multiplicity vanishes. This measurable linear minimiser belongs to 𝒦 by the rank and kinetic bounds. Theorem 2(a) gives the same linear minimum for γ\*. Equivalently, the concave function L(ρ\*,μ) of μ has left and right derivatives 2(n−N(μ)) and 2(n−N(μ+)), respectively. The count bound permits the one-sided derivatives under the integral. The conditions left derivative ≥ 0 and right derivative ≤ 0 characterise the same maximising levels. Substitution in (0) proves I=L(ρ\*,μ). Equality of the mean forces pointwise linear optimality a.e., hence the filled/empty blocks with arbitrary feasible occupation on the Fermi space. The constant-fraction construction need not itself have the correct nonlinear density. Empty Fermi space a.e. suffices for uniqueness of the filling even without an open gap. Vanishing density of states at one energy does not imply an open gap.

Here are explicit tests of the quantifiers. Take the reciprocal lattice ℤ³, B=[−½,½]³, n=1, V=0. On two fixed distinct plane waves replace the kinetic block T₂(k) by a continuous negative definite matrix D(k), leaving all other levels kinetic. This is admissible with h=−1 on the two columns of (T₂−D)^{1/2} embedded in the full space. Diagonal plane-wave occupations with mean trace one have constant density and zero Hartree energy.

* For D=−1 times the identity, either wave, half of each, or both on half the zone and neither on the rest minimise. The last state need not belong to 𝒦_n. This shows why touching proves equality of values without identifying all states. For D=diag(−2,−1) the unique occupied projector supplies the examples in §§3–5 of the repairs above.
* For a distinction between H° and H\*, let x=k₁ and take eigenvectors (e₁±e₂)/√2 in the two-wave block, with respective levels −1+min(x,0) and −1+max(x,0). Occupy both for x<0 and neither for x>0. The density is constant and the filling is optimal at μ=−1, so this is a global minimiser. The unrestricted bands touch. Any restricted global minimiser would have to occupy just the plus vector a.e. by the linear equality conditions. Its interference density is nonconstant, contradicting density uniqueness. Restricted attainment therefore gives I_n>I. Theorem 6 does **not** work with the unrestricted operator substituted for H° in the touching case.
* For an exact overlapping example put D=diag(−2+x,−3/2+x). The direct gap is 1/2, M=−3/2, m=−2. The restricted first-wave state gives I_n=−4. At μ=−7/4 occupy wave one for x<1/4 and wave two for x<−1/4. The mean trace is one. Integrating the two affine levels on these intervals, including spin, gives I=−33/8. Taking s constant gives exactly this L by elementary integration. Thus a literal general impossibility claim fails even as a claim about obtaining numbers. The dual identity by itself supplies no general effective algorithm. The width obstruction I_n−I applies when the **upper end bounds a restricted trial energy**. Merely using restricted trials somewhere in a method does not impose this limitation on other upper estimates.

## Finite numerical attacks

These are tests of the algebra, separate from the infinite-dimensional proofs. I used only local code. The real symmetric calculations used a Jacobi eigensolver and tolerance 10⁻⁹. The two-site search used exact fractions.

* In 320 four-wave models with four equally weighted k points I used G = 0, ±e₁, e₂ and planar k = (−.4,.2), (−.15,−.3), (.21,−.22), (.44,.33), with third coordinate zero. The positive definite interaction on the nonzero differences was diagonal, 1/(π²|G|²), the compression of the cubic Coulomb model. I chose random orthogonal eigenframes from symmetric matrices (seed 3902), n=1,2, prescribed a restricted spectrum and filled to n including fractions. Subtracting the resulting Hartree matrix from the target Hamiltonian constructs a bare Hamiltonian with that known self-consistent solution. The bare correction to T can have either sign. There were 128 gapped cases including repeated levels, 128 touching cases including flat partial fillings and 64 overlapping cases split between strict direct gaps and degeneracies. For each I tested five mixtures with random projectors and signed trial coefficients. I checked the square, midpoint, first variation, both density bounds on the appropriate class, shifted minima, dual inequality and equality where the prescribed solution is global, and strict transfer descent in every overlap. I checked Lemma 3 and both level shifts for all four trial eigenvectors/levels at each k, and (3)'s consequences for random bounded and T+1 dominated observables in the gapped cases. For (a,b) I could restrict the sums to the finite differences. For (c) I used α=1 and the four-term shifted sum ≤4, already below the full zero-shift sum by its first shells. For (d) I used g₋ rounded up to 0.428 at t₀=1. No violation. Maximum absolute identity or eigenvalue discrepancy was below 8×10⁻¹⁵.
* A further 400 tilted two-column frames in four dimensions used a shear, rotations within the frame, a non-diagonal compressed block, and symmetric perturbations of norm .01. I tested the block lower sum, frame and residual correction, positivity and trace q of the upper density correction, and level and energy perturbation bounds. Largest positive violation or equality discrepancy was below 4×10⁻¹⁵.
* I exhaustively solved 2,500 diagonal two-site, two-k problems, n=1, equal weights, four bare entries independently in {−2,−1,0,1,2}. Interaction matrices had upper triangles (1,0,1), (2,1,2), (2,−1,1), (1,1,3), all positive definite. For total site-one occupancy x the spin density is (x,2−x). For the unrestricted linear cost fill each site's cheaper k first. For the restricted cost start at site two and switch in order of the two cost differences. Add the quadratic density term and minimise on [0,1] and [1,2] individually. With diagonal observables every attainable density and cost is represented by diagonal occupations. Both linear dual values at the resulting densities matched exactly. The restricted test gave 576 gaps, 1,162 touches and 762 overlaps. Equality of the two minima held exactly in the first two groups and nowhere else. There were 75 cases with both restricted fibres degenerate and x=1, admitting distinct minimisers, and 284 strict cases with **unrestricted** touching. These motivated the continuous example above.

Finite models cannot test weak-star compactness, null-set choices or infinite tails. I found no numerical counterexample to the repaired mathematical implications.

## Numerical reconstruction

### Blind calculation

I completed my first calculation from the three input records and the notes before reading `evaluate.py` or `results.json`. Where the supplied text was incomplete I assumed the standard two-coefficient local GTH form, He parameters (Z,r,C₁,C₂)=(2,0.2,−9.11202340,1.69836797), ideal hcp at the same atomic volume as fcc, and no negative Ar projector term. I inferred t₀=1, ½, ½ by matching the heat sums after first trying other positive splitting times. The later program agrees with those choices. This is independent arithmetic, with common or inferred physical inputs.

For fcc I enumerated all-even and all-odd integer triples in units 2π/a, with a=10.04 and 7.4 bohr for Ar and He. Volumes a³/4 are 253.012016 and 101.306. For hcp use a²=27.38, c²=8a²/3, Ω=202.612, and

    |G|² = π² [32(i²+ij+j²)+9l²]/(6a²).

For Ar the record specifies (8,0.4,−7.1,0). For x=|G|²>0 and q²=r²x I used

    V_G = (2/Ω) F_G exp(−q²/2)
          [−4πZ/x + (2π)^{3/2} r³ (C₁+C₂(3−q²))].

The factor 2 converts the potential from Ha to Ry. F_G=1 for fcc. For hcp the sites ±(⅓,⅔,¼) give 2 cos(2π[(i+2j)/3+l/4]). In the absolute sum I grouped by i²+ij+j² and l. The modulus for even l is 2 or 1 according as i−j is or is not divisible by 3, and for odd l it is 0 or √3. This agrees with the code's twelfths of a turn. A structure-factor zero suppresses that ionic coefficient only. I counted 39,597, 86,547 and 159,571 waves including zero at Ar index 1126, fcc He radius 37 and hcp He radius 36, matching the records.

I subtracted the exact rational endpoints for w, ignoring the decimal energies. For helium I took m=−μ_low/(1+ε_high)+τ and ℓ=51/1024−τ using the indicated centre ± radius strings, with 10⁻²² added to each printed τ. For Ar I obtained m=ν−μ/(1+ε)+e+τ from the exact entries, equal to the `trial_gap.w0` upper fraction. The exact lower input is 128469/200000 for the full operator by the record. I used neither a second Taylor loss nor a second rounding correction. Here e≈2.5598280542×10⁻¹¹ and τ≈1.8446011537×10⁻¹³.

To avoid a slow fourth-power truncation I split the heat integral at u=1/8 and used the direct lattice Λ at small times. With h=8π/Ω and x=|G|²,

    σ₄/h = 2√u Ω/(4π)^{3/2} − u²/2
           + Σ_{G≠0} (1+ux) exp(−ux)/x²
           + Ω/(4π)^{3/2} Σ_{R∈Λ, R≠0} ∫₀ᵘ t^{−1/2} exp(−|R|²/(4t)) dt,
    S(y) = 4y σ₄ + h Σ_{0<x<4y} (x−4y)/x².

The first formula follows by integrating t exp(−tx) and using Poisson on the full small-time sum before removing zero. In the second the correction is finite and negative. For an upper bound on S one must bound the correction in the correct direction too.

**Independent tail bounds.** I extended the reciprocal sums to radius 60 in the enclosure check. Minimum reciprocal separation exceeds 0.70 and minimum direct separation exceeds 5. Disjoint balls of radius b give at most ((j+1+b)/b)³ centres in j≤radius<j+1. With b=.35 and j≥60, each local, heat or split reciprocal summand including prefactors is bounded by 10(1+(j+1)²) exp(−.02j²). The first shell bound is <1.1×10⁻²⁰ and successive bounds decrease by a factor <0.11. For the omitted direct term including h use b=2.5 from j=5, bound the integral by 2√u exp(−2j²) and multiply by hΩ/(4π)^{3/2}. The first shell is <4×10⁻²¹ and the ratio <10⁻⁸. An allowance [0,10⁻¹⁸] per sum more than covers these tails. The initial decimal pass used a shorter heat cutoff and a different strict supersolution. Starting at m+0.01, iterating m+Δ(t) eight times, adding 10⁻¹⁸ and checking the strict inequality gave gaps about 0.12882509128, 0.13082599133 and 0.12934337815. The table uses the independently enclosed sums with the same supersolution rule as the comparison run to isolate tail effects.

### Side-by-side results

Each cell gives **my value / published value**. My extra digits are for comparison, rounded to nearest here. The paper numbers are one-sided bounds. Levels are bounds, not estimates of spectral extrema. Energy units are Ry per primitive cell for w and Ry for levels. The published column for 2ng₋ is implicit in the printed g₋ and n and is shown as their product.

| Quantity | Ar | fcc He | hcp He |
|---|---:|---:|---:|
| w | 9.93343632645e−9 / 9.93344e−9 | 1.34011818361e−8 / 1.34012e−8 | 5.04520071550e−8 / 5.04521e−8 |
| √(2w), both distances, also a of 3(b) | 0.0001409498941 / 0.000140950 | 0.0001637142745 / 0.000163715 | 0.0003176539222 / 0.000317654 |
| Σ abs(V_G) | 38.8158317952 / 38.8159 | 31.7033657955 / 31.7034 | 39.5494267912 / 39.5502 |
| g₋ | 0.4137266427 / 0.413727 | 0.6047038340 / 0.604704 | 0.8641283273 / 0.864129 |
| 2ng₋ | 3.309813142 / 3.309816 | 1.209407668 / 1.209408 | 3.456513309 / 3.456516 |
| K, nonlocal loss zero | 42.1256449371 / 42.1257 | 32.9127734635 / 32.9128 | 43.0059401005 / 43.0067 |
| σ₄ | 1.6290089881 / 1.63349 | 1.2006639952 / 1.20397 | 2.0154182459 / 2.02369 |
| b of 3(b) | 0.0002296086444 / 0.000230240 | 0.0001965658349 / 0.000197106 | 0.0006402055107 / 0.000642832 |
| trial λ_n upper | 0.511916112692 / 0.511917 | −0.082753013298 / −0.0827530 | −0.083162544080 / −0.0831625 |
| trial λ_{n+1} lower | 0.642345 / 0.642344 | 0.049804687482 / 0.0498046 | 0.049804687476 / 0.0498046 |
| self-consistent λ_n upper | 0.512717698738 / 0.512728 | −0.081887607003 / −0.0818809 | −0.081351327022 / −0.0813121 |
| self-consistent λ_{n+1} lower | 0.641542789252 / 0.641533 | 0.048938383501 / 0.0489316 | 0.047992049398 / 0.0479528 |
| indirect gap lower | **0.128825090513 / 0.128806** | **0.130825990504 / 0.130812** | **0.129343376420 / 0.129265** |

The independent summation would support lower bounds **0.128825, 0.130825 and 0.129343** under the same inputs. The differences are primarily the looser fourth-power tails, plus the hcp local tail. They do not signal an invalid inequality.

### Replaying the authors' choices after the blind pass

I read the two withheld files and reimplemented the cutoff and tail formulas, retaining my separate integer lattice enumeration. For the rounding check I also used fixed-point integer intervals with scale 10⁴⁸, floor and ceiling on products and quotients, integer square roots and a π bracket from 16 atan(1/5)−4 atan(1/239) using 42 alternating terms per arctangent and a unit of last-place slack. For exp(−x) I halved x to ≤¼, enclosed the alternating Taylor polynomial through degree 32 with error ≤(¼)³³/33! <10⁻⁴⁸, then squared back. Powers of a single enclosed exponential give the integer shells. All 63 published comparisons passed with these enclosures, including a check at α²=p²/3 for the L² form bound. This verifies the inequalities independently of the original ball library. My decimal search over all eight choices found the minimiser α²=p²/3 for each crystal.

| Reconstructed quantity before display rounding | Ar | fcc He | hcp He |
|---|---:|---:|---:|
| nonzero points counted | 265002 | 265002 | 102048 |
| cutoff radius R | 39.580033 | 53.700477 | 31.003985 |
| cell radius ρ | 1.625916 | 2.205972 | 1.754202 |
| start A=R−2ρ | 36.328201 | 49.288533 | 27.495580 |
| r²A² | 211.158115 | 97.174378 | 30.240277 |
| local tail allowance | 5.15e−44 | 4.98e−18 | 0.000756287945 |
| tail allowance in σ₄ | 0.0366402721 | 0.0270057783 | 0.0493242556 |
| Σ abs(V_G) with allowance | 38.8158317952 | 31.7033657955 | 39.5501790523 |
| K | 42.1256449371 | 32.9127734635 | 43.0066923616 |
| σ₄ | 1.63348381110 | 1.20396217153 | 2.02368647848 |
| p²=ℓ+K | 42.7679899371 | 32.9625781510 | 43.0564970491 |
| Lemma 3(a), downward shift | 0.000811634467 | 0.000873005161 | 0.001851856937 |
| Lemma 3(b), unsplit | 0.002356196934 | 0.002062688041 | 0.005930279735 |
| Lemma 3(c) | 0.003849553071 | 0.002702194447 | 0.012949179121 |
| upward shift | 0.000810988670 | 0.000872087736 | 0.001850348303 |
| trial gap lower | 0.130428887308 | 0.132557700780 | 0.132967231556 |
| self-consistent top | 0.512727101362 | −0.081880925563 | −0.081312195778 |
| self-consistent bottom | 0.641533365533 | 0.048931682320 | 0.047952830539 |
| gap | **0.128806264171** | **0.130812607883** | **0.129265026317** |
| Theorem 5(a) | 7.7119202163e−8 | 1.0244564383e−7 | 3.9029897407e−7 |
| Theorem 5(b), norm one | 0.001571082139 | 0.000905503268 | 0.002499737097 |
| Theorem 5(c) | 0.097097934165 | 0.043403808838 | 0.155497485006 |

**Packing and monotonicity.** The fcc integer change of basis has image exactly the same-parity triples, with inverse coordinates half-sums of two entries. Thus 2g_i²≤N. In hcp, completing the planar square gives 32(i²+ij+j²)≥24 max(i²,j²), and N≥9l². The search boxes cover the balls. The centred reciprocal parallelepiped fits inside the half-sum of the basis lengths used in the program. For a centre |G|>R and y in its cell, |y|>R−ρ and |y|−ρ ≤ |G|. A nonnegative decreasing radial comparison φ on [A,∞) therefore bounds φ(|G|) from above by φ(|y|−ρ). Integrate over the disjoint cells, divide by (2π)³/Ω and set z=|y|−ρ. This gives

    Ω/(2π²) ∫_A^∞ (z+ρ)² φ(z) dz.

For z^{-4} the factor after Ω/(2π²) is 1/A+ρ/A²+ρ²/(3A³). The S tail uses 4p² times that sum, valid even without saturation assumptions. For the resolvent tail (z²+α²)^{-2} ≤ z^{-4}. For exp(−cz²) use (1+ρ/A)² z² and integrate by parts, bounding the remaining integral of exp(−cz²) by exp(−cA²)/(2cA). For g₋ the extra z^{-2} is bounded by A^{-2}. These comparisons all decrease where used.

For the local potential, take absolute polynomial coefficients and bound the structure modulus by the atom count. Retain half the Gaussian for integration. With y=r²z², the derivative of (3+y)exp(−y/4) is (1−y)exp(−y/4)/4. It decreases throughout the required range since all three starts have y>1. The constant and inverse-square terms multiplied by this half Gaussian also decrease. The remaining exp(−y/4) has the program's tail bound. The hcp change from integer cutoff 4000 to 16000 increases its own radius from 15.50 to 31.00, still below both fcc radii. At 4000 I get a local tail allowance 38.72 out of a total bound 76.88, consistent with the comment about half.

**Inputs and rounding.** The supplied Ar local parameters, charge, cell and band count agree. The hard-coded Ar symmetric 2×2 block has positive first entry and exact determinant 52.7146893418714789. The scalar is 4.97880101>0. Copies over magnetic indices preserve positivity. The test rejects some singular positive semidefinite blocks, a conservative restriction irrelevant here. No source table for these block entries is among the three records. The exact Ar terms also check against the formula for the two energy ends, with about 1.85×10⁻²² Ry of outward slack on each side. For He, recomputing Theorem A from the outward extremes of the printed summaries gives lower values about 6.24×10⁻¹⁴ and 2.81×10⁻¹⁴ Ry below the recorded lower ends. Such summaries cannot recover all working precision. The program's τ inflation by 1+2⁻⁴⁰ safely covers ordinary nearest binary64 and decimal conversion of these normal numbers. The conversion margin cannot establish how τ was certified upstream. My slightly larger allowance changes no displayed result.

The script uses upper endpoints for positive sums and for m, lower endpoints for ℓ and the final gap. A lower trial level is passed to Theorem 4(a) as the **chosen** ℓ, so no monotonicity of ℓ−Δ(ℓ) need be assumed. For (b) it tests t=m+2Δ(m) and then up to six candidates m+(1+2⁻²⁰)Δ(t), keeping a new one only if it separately passes t_new>m+Δ(t_new). Minimum margins in my replay were about 7.73×10⁻¹⁰, 8.32×10⁻¹⁰ and 1.76×10⁻⁹. Rounding to six significant digits by ceiling for upper values, including negative tops, and floor for lower values is correct. The exact Ar lower input 0.642345 is on a decimal boundary. Taking a dyadic ball lower endpoint first explains 0.642344. Subtraction uses unrounded levels. For hcp the printed levels alone give only 0.1292649, while the actual computation clears 0.129265 by about 2.63×10⁻⁸. Likewise the printed K need not equal a sum of independently rounded components.

**Fallback.** Using upper edges of the recorded a, c_K and q gives additions to √(2w) of at most 5.28336×10⁻⁶, 8.58700×10⁻⁷, 3.16488×10⁻⁷ respectively. Repeating the same shift tests with those distances costs approximately 6.08225×10⁻⁵, 9.15324×10⁻⁶ and 3.68864×10⁻⁶ Ry of gap. This verifies the stated scale. It is unnecessary for the affine certificates.

## What I did not check

I did not reproduce the original energy or all-k trial certificates, inspect the missing trial files, certify their symmetries, determine the upstream rounding of their data, or independently certify the Ar projector approximation and curvature. I took the exact endpoints and the recorded level and error assertions as inputs. The supplied files do not establish every model parameter independently of the evaluator. Python-flint was unavailable, so I reviewed the script and checked its mathematics and outputs using my own arithmetic without executing the original program. I made no external reference, priority, or real-crystal checks. The examples prove existence of solvable overlapping models under the given hypotheses. They give no general efficiency guarantee or claim about the behaviour of a specific approximation scheme near a Fermi surface.
