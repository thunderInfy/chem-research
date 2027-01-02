# A lower bound for a crystal with LDA exchange, without convexity

*Status, 1 January 2027: the theorems are paper proofs by one of us. Nobody else has read them and nothing is in Lean. Their hypotheses are checked only in floats, at small cutoffs and few k-points, so **no crystal is certified here**. Labels: [paper] proved on paper, [tested] tried on random states, [float] computed without error control, [conjecture].*

**Answer.** The sketch we started from becomes a theorem. A projector P that fills the levels below one number ν, for the operator of its own density, is a minimiser if two linear periodic operators keep a sign at every k. The basis is infinite and the energy need not be convex.

| among which states is P a minimiser | hypothesis | fcc helium | fcc argon | diamond |
|---|---|---|---|---|
| near P, same period (Theorem 2) | gap left after (8/9)cρ^{1/3} is taken off the empty states | holds, margin +0.86 Ry | holds, +0.30 Ry | **fails, −0.34 Ry** |
| all states, same period, closed shell (Theorem 3) | the same with a price for kinetic energy, for each number n of excited pairs | holds, +0.08 Ry | fails, −0.31 Ry | not run; Theorem 1 misses by 1.4 Ry |
| all states, any supercell, collinear spin (Theorem 1) | one linear condition for all n | fails, −0.16 Ry | fails, −0.41 Ry | fails, −1.42 Ry |

All margins are [float]. A failed condition does not say that P is not the minimiser. For diamond the second variation is positive in floats on lattice-periodic changes (section 7), so there the pointwise estimate is too crude.

## 1. Model

Hartree units. Λ is the lattice, Ω the volume of the cell, ⨍ the mean over the zone. A state is a measurable family γ = (γ_k) of operators on L²(cell) with 0 ≤ γ_k ≤ 1, ⨍Tr γ_k = N and finite kinetic energy. Its density is ρ_γ(x) = 2⨍γ_k(x,x). With T_k = ½|G+k|²,

    E(γ) = 2⨍Tr[(T_k + V_k)γ_k] + ½D(ρ_γ,ρ_γ) − c∫ρ_γ^{4/3},      c = (3/4)(3/π)^{1/3} = 0.7386.

V_k is bounded and self-adjoint (a local pseudopotential plus separable projectors). D is the periodic Coulomb form without G = 0. So this is definition (C) of [`theorems.md`](theorems.md) in Hartree, plus exchange. The model is **periodic and spin-unpolarised**, except where supercells or spin are named. There is no correlation before section 9.

**P** = (P_k) is a family of projectors with ⨍Tr P_k = N, density ρ and Q = 1 − P. Put H = T + V + V_H[ρ] − (4/3)cρ^{1/3}.

**Hypothesis (S).** P_k is the spectral projector of H_k below ν, one ν for all k. It makes P self-consistent. Section 8 removes it.

*Traces.* Tr Hγ means the value of the form. ρ is a sum over finitely many bands of H, whose eigenfunctions are bounded uniformly in k, so ρ, ρ^{1/3} and V_H[ρ] are bounded. All terms below are then finite for every state.

## 2. The identity and the density range

Write A = P − PγP, B = QγQ, X = QγP, δ = ρ_γ − ρ, and ρ_A, ρ_B for the densities of A and B with the factor 2.

**Lemma 1 [paper, tested].** A, B ≥ 0, and ⨍Tr A = ⨍Tr B =: n. With h(s) = s^{8/3} − (4/3)s² + 1/3 and s = √(ρ_γ/ρ),

    E(γ) − E(P) = 2⨍Tr[(H−ν)B] + 2⨍Tr[(ν−H)A] + ½D(δ,δ) − ∫ cρ^{4/3} h(s).          (1)

*Proof.* The Hartree term is quadratic. The exchange term minus its linear part is −c[ρ_γ^{4/3} − ρ^{4/3} − (4/3)ρ^{1/3}δ] = −cρ^{4/3}h(s), since ρ^{1/3}ρ_γ = ρ^{4/3}s². The linear part is 2⨍Tr H(γ−P). H has no block between P and Q, so this is 2⨍Tr HB − 2⨍Tr HA. Since ⨍Tr(γ−P) = 0, the two zone means of the traces agree, and ν·2n may be added and taken off. Where ρ = 0 the integrand is read as cρ_γ^{4/3}. ∎

Only the *zone means* of the traces agree. At a single k, Tr A_k ≠ Tr B_k in general. That is why ν must not depend on k: every empty level must lie above every occupied one, also between different k.

**Lemma 2 [paper, tested].** At almost every x, with a = ρ_A/ρ ∈ [0,1] and b = ρ_B/ρ, |√(1−a) − √b| ≤ s ≤ √(1−a) + √b.

*Proof.* In the Hilbert space of the direct integral over k (with the spin factor 2), let f = √γ P δ_x and g = √γ Q δ_x. For finite-rank γ with smooth orbitals these are vectors, and the general case follows by expanding γ in its eigenfunctions. Then ‖f‖² is the density of PγP, which is ρ − ρ_A, ‖g‖² = ρ_B and ‖f+g‖² = ρ_γ. This is the triangle inequality. ∎

The factor 2 and the zone mean are inside the norm, so they cost nothing.

**Lemma 3 [paper, tested].** Let t = √b.

1. For s ≥ 1: h(s) ≤ h(1+t) ≤ (8/9)t² + t^{8/3}. The constant 1 in front of t^{8/3} is the smallest possible.
2. For s ≤ 1: h(s) ≤ (8/9)b + a/3.

*Proof.* h'(s) = (8/3)(s^{5/3} − s), so h falls on [0,1] and rises after 1. Also h(0) = 1/3, h(1) = 0, h''(s) = (40/9)s^{2/3} − 8/3, h''(1) = 16/9 and h''' > 0.

(1) s ≤ 1+t by Lemma 2, and h rises. Let g(t) = (8/9)t² + t^{8/3} − h(1+t). Then g(0) = g'(0) = 0 and g'' = (40/9)[1 + t^{2/3} − (1+t)^{2/3}] ≥ 0. As t → ∞, h(1+t)/t^{8/3} → 1.

(2) Let q = √(1−a). If t > q then b ≥ 1−a, and (8/9)b + a/3 ≥ 8/9 − 5a/9 ≥ 1/3 ≥ h(s). If t ≤ q, h falls and s ≥ q − t, so it is enough to take s = q − t. Then a = 1 − (s+t)², and the claim is

    F(t) = (5/9)t² − (2/3)st + s² − s^{8/3} ≥ 0      for 0 ≤ t ≤ 1−s.

The minimum over all t is at t = 3s/5 with value (4/5)s² − s^{8/3}. For s ≤ 5/8 it is ≥ 0, because s^{2/3} ≤ 0.732 < 4/5. For s > 5/8 we have 1−s < 3s/5, so F falls on the interval and its least value is F(1−s) = (8/9)(1−s)² − h(s). This is ≥ 0 because h'' ≤ 16/9 on [0,1]. ∎

So the singular second derivative of ρ^{4/3} does cancel: the loss is at most c[(8/9)ρ^{1/3}ρ_B + ρ_B^{4/3} + ⅓ρ^{1/3}ρ_A], also where ρ is small or 0. The sketch had left the last two constants open. They are 1 and 1/3.

## 3. Theorem 1: a global condition, linear in the state

**Kinetic inequality.** K∫_cell ρ_B^{5/3} ≤ 2⨍Tr T B for 0 ≤ B ≤ 1, with K = (3/10)(3π²)^{2/3}·1.456^{−2/3} = 2.2351 Ha. This is the Lieb–Thirring inequality per cell for periodic operators. It has the same constant as in the whole space (Frank, Gontier and Lewin, arXiv:2010.02981, Theorem 1.1), and 1.456 is the factor of Frank, Hundertmark, Jex and Nam (2021), arXiv:1808.09017. Both are **imported, not proved here**. There is no correction for the mean on a torus, because all k are averaged. At one fixed k such an inequality is false: at k = 0 the constant function has no kinetic energy.

For a share 0 < θ ≤ 1 put σ(x) = θKρ(x)^{1/3}/c, w(σ) = sup_{t>0}[h(1+t)/t² − σt^{4/3}] and

    U_θ = cρ^{1/3}w(σ),      (8/9)cρ^{1/3} ≤ U_θ ≤ (8/9)cρ^{1/3} + c²/(4θK),      c²/(4K) = 0.0610.

In vacuum U_θ = c²/(4θK). The upper bound is Lemma 3 with cρ_B^{4/3} ≤ θKρ_B^{5/3} + c²ρ_B/(4θK).

**Theorem 1 [paper].** Assume (S), and that for some θ, at every k,

    Q(H − ν − θT − U_θ)Q ≥ 0      and      P(ν − H − ⅓cρ^{1/3})P ≥ 0.                    (2)

Then E(P) = min E. This also holds against all states of every supercell (energy per cell), and against collinear spin-polarised states with exchange energy −2^{1/3}c Σ_σ∫ρ_σ^{4/3} and only the total number of electrons fixed.

*Proof.* By definition of w, h(1+t) ≤ w t² + σt^{10/3}, and cρ^{4/3}σt^{10/3} = θKρ_B^{5/3}. Since h(1+t) ≥ (8/9)t², Lemma 3 gives in both cases

    cρ^{4/3}h(s) ≤ U_θρ_B + ⅓cρ^{1/3}ρ_A + θKρ_B^{5/3}.

Put this into (1), use the kinetic inequality and drop D ≥ 0. Then E(γ) − E(P) is at least 2⨍Tr[(H−ν−θT−U_θ)B] + 2⨍Tr[(ν−H−⅓cρ^{1/3})A] ≥ 0.

*Supercell.* P, H and (2) fold into the smaller zone unchanged, and the kinetic inequality holds for every period. *Spin.* For each spin use the same steps with ρ/2 for ρ. The exchange constant becomes 2^{1/3}c and the kinetic one 2^{2/3}K, so 2^{1/3}c(ρ/2)^{1/3} = cρ^{1/3} and σ is unchanged. The traces agree only after summing over spin, which is enough for one ν. ∎

**Corollary (what a failed certificate still gives) [paper].** Let M_Q and M_P be the operators in (2) on the ranges of Q and P. For any ν and θ < 1, E(P) ≥ min E ≥ E(P) − 2⨍Tr(M_Q)₋ − 2⨍Tr(M_P)₋. The negative parts have finite rank.

Non-collinear spin is not treated.

## 4. Theorem 2: a local minimum with an explicit neighbourhood

Assume (S), ρ > 0, and numbers κ > 0, κ_P ≥ 0, β ≥ 0 with, at every k,

    Q(H − ν − (8/9)cρ^{1/3})Q ≥ κ,     P(ν − H)P ≥ κ_P,     H − ν − (8/9)cρ^{1/3} ≥ T − β.       (3)

Put R = sup ρ^{1/3}, M = sup_{k,x} 2P_k(x,x)/ρ(x), S = Σ_G(1+|G|²)^{−2}, η = √(Mn) and L = 2^{2/3}(S/Ω)^{1/3}(2κ)^{−1/3}(2 + (1+2β)/κ)^{2/3}.

**Theorem 2 [paper].** Let n₀ be such that for all 0 < n ≤ n₀

    cLn^{1/3} ≤ 1     and     κ(1 − cLn^{1/3}) + κ_P > (8/9)cR(2η + η²).                        (4)

Such n₀ > 0 exists. Then E(γ) > E(P) for every Λ-periodic closed-shell state γ ≠ P with n = ⨍Tr(P − PγP) ≤ n₀, in particular if (⨍‖γ_k − P_k‖²_HS)^{1/2} ≤ n₀/√N.

*Proof.* A_k ≤ (Tr A_k)P_k, so ρ_A ≤ Mnρ and a ≤ η².

*Case s ≤ 1.* √(1−a) ≥ 1−a gives 1−s ≤ a+t. Since h'' ≤ 16/9, h(s) ≤ (8/9)(a+t)² = (8/9)(b + 2at + a²). Now 2at ≤ ηb + a²/η ≤ ηb + ηa and a² ≤ η²a. So h(s) ≤ (8/9)[(1+η)b + (η+η²)a].

*Case s ≥ 1.* h(s) ≤ (8/9)b + t^{8/3}.

Together, the loss is at most (8/9)cρ^{1/3}[(1+η)ρ_B + (η+η²)ρ_A] + cρ_B^{4/3}. Let 𝓔 = 2⨍Tr[(H−ν−(8/9)cρ^{1/3})B] ≥ 2κn.

*Bound of ∫ρ_B^{4/3}.* Let u = √ρ_B, so ∫u² = 2n and ∫|∇u|² ≤ 2T_B with T_B = 2⨍Tr T B (Hoffmann-Ostenhof). Hölder gives ∫u^{8/3} ≤ (∫u²)^{2/3}(∫u⁴)^{1/3}. Hausdorff–Young, and Hölder on the coefficients with weights 1+|G|², give ∫u⁴ ≤ (S/Ω)(2n + 2T_B)². By (3), T_B ≤ 𝓔 + 2βn. With 2n ≤ 𝓔/κ this is 2n + 2T_B ≤ 𝓔(2 + (1+2β)/κ), and 𝓔^{−1/3} ≤ (2κn)^{−1/3}. So ∫ρ_B^{4/3} ≤ Ln^{1/3}𝓔.

*Sum.* As ∫ρ_A = ∫ρ_B = 2n, (1) gives

    E(γ) − E(P) ≥ 𝓔(1 − cLn^{1/3}) + 2κ_P n − (8/9)cR·2n(2η + η²) ≥ 2n[κ(1−cLn^{1/3}) + κ_P − (8/9)cR(2η+η²)] > 0.

If n = 0, then A = B = 0. Since X\*X ≤ A − A², also X = 0 and γ = P.

*Neighbourhood.* n = −⨍Tr P(γ−P)P ≤ √N(⨍‖γ−P‖²_HS)^{1/2}. Conversely ⨍‖γ−P‖²_HS = ⨍Tr(A² + B² + 2X\*X) ≤ 2n. ∎

The neighbourhood is small: for fcc helium (cutoff 30 Ry) n₀ ≈ 0.0012 pairs per cell [float; `study.py radius`]. In a supercell M grows with the number of cells and n₀ shrinks. That is a limit of the method: a localised excitation is small per cell but not small where it sits. The local *condition* (3) is the same for all supercells.

## 5. Theorem 3: a global condition for each number of excited pairs

Theorem 1 pays ⅓cρ^{1/3} on the occupied states even when few electrons move. For small a the true price is quadratic in a.

For n ∈ (0,N] let ā(x;n) be the integral of k ↦ 2P_k(x,x)/ρ(x) over the share min(n,1) of the zone where it is largest. Then a ≤ ā, because A_k ≤ min(1, Tr A_k)P_k. For u ≥ 8/9 put

    v(u,ā) = sup{ (h(s) − ub)/a : 0 < a ≤ ā, b ≥ 0, s ≥ |√(1−a) − √b|, s ≤ 1 } ∈ [0, ⅓].

For a share θ and a function u(x) ≥ w(σ(x)), let F_B(n) be the energy of filling the lowest levels of Q(H − θT − ucρ^{1/3})Q with n states per cell, and F_A(n) that of filling the highest levels of P(H + v(u,ā(·;n))cρ^{1/3})P with n.

**Theorem 3 [paper].** If (S) holds and for every n ∈ (0,N] some θ, u give G(n) = F_B(n) − F_A(n) ≥ 0, then E(P) = min E among all Λ-periodic closed-shell states. In any case min E ≥ E(P) + 2 min(0, inf_n G(n)).

*Proof.* As in Theorem 1, with h(s) ≤ ub + va for s ≤ 1. The bathtub principle bounds the two traces by F_B and F_A, since 0 ≤ B ≤ Q, 0 ≤ A ≤ P and both have zone mean n. ∎

*Finitely many n are enough [paper].* At a fixed price function, F_B is convex in n, F_A is concave and G(0) = 0, so G(n)/n does not decrease. ā and v do not decrease in n. So on [n₁,n₂] use the price of n₂: if the result is ≥ 0 at n₁ it is ≥ 0 on the whole interval. On the first interval use the limit n₁ → 0. The program does this.

**Limits.** In a supercell of L³ cells ā becomes min(1, L³Mn), and for large L the condition returns to that of Theorem 1. With spin polarisation the numbers excited in the two spin channels are free, and ā would be needed for each. Neither is covered. So for helium we do *not* exclude, even in floats, a broken symmetry with a larger period or with spin.

## 6. Numbers [float]

Program, commands and raw output: [`experiments/lda_modified_gap`](../experiments/lda_modified_gap/README.md). GTH pseudopotentials and lattice constants of the earlier notes, self-consistent with exchange only. Ry. The k-points are the irreducible ones of an m³ grid plus W, K and 0.85 X.

| crystal, cutoff, m | gap | local margin | Theorem 1, best θ | Theorem 3 |
|---|---|---|---|---|
| fcc He, 20 Ry, 4 | 1.062 | **+0.828** | −0.134 (θ = 0.2) | +0.092, M = 4.05 |
| fcc He, 20 Ry, 6 | | | | +0.089, M = 4.31 |
| fcc He, 30 Ry, 4 | 1.114 | **+0.861** | −0.161 (θ = 0.2) | **+0.078**, M = 6.91 |
| fcc Ar, 15 Ry, 4 | 0.620 | **+0.327** | −0.380 (θ = 0.2) | **−0.315**, M = 1.73 |
| fcc Ar, 20 Ry, 4 | 0.595 | **+0.303** | −0.407 (θ = 0.2) | |
| diamond, 15 Ry, 4 | 0.143 | **−0.460** | −1.383 (θ = 0.2) | |
| diamond, 25 Ry, 4 | 0.274 | **−0.343** | −1.419 (θ = 0.1) | |

Local margin: lowest level of Q(H − (8/9)cρ^{1/3})Q minus the top of the occupied bands. Theorem 1: lowest level of Q(H−θT−U_θ)Q minus the top of P(H+⅓cρ^{1/3})P. Theorem 3: the smallest G(n)/n.

Against the expectation written before the first run: the local margins were right in sign for all three and close in size. For Theorem 1 we had expected about +0.2 for helium and found −0.16. Theorem 3 was made after that result, so the expectation says nothing about it.

**Argon.** Theorem 3 fails for nearly every n: the margin is −0.15 Ry per pair as n → 0 and turns positive only above n ≈ 3.8 of N = 4. What the run then gives is min E ≥ E(P) − 1.17 Ry per cell (2 min G, among closed-shell states of the same period). That is a true kind of statement but useless in size: the width proved for the model without exchange is 10⁻⁸ Ry. So for argon this method gives a local minimum only.

**Diamond.** The local condition fails by more than the gap itself. From 15 to 25 Ry the margin rose by 0.12 Ry, because the gap itself was not converged at 15 Ry (0.14 against 0.27). We expect the gap to end near 0.30 Ry, so the margin should stay below −0.3 Ry [estimate]. A finer k-mesh can only lower it.

**Convergence.** The cutoffs are low for these pseudopotentials. Between the two cutoffs the local margin moved by 0.03 Ry for helium and by −0.02 Ry for argon, small against +0.86 and +0.30. Runs at 50, 40 and 30 Ry were started and stopped unfinished, for lack of computer time, so nothing is known above the cutoffs in the table.

## 7. The Hartree term, and diamond

(1/2)D(δ,δ) is dropped in all three theorems. We asked what is lost by this. Writing Δ for the energy differences between empty and occupied levels, the second variation at P on the off-diagonal part X is

    2⨍Σ Δ|X|² + ½D(δ₁,δ₁) − (2/9)c∫ρ^{−2/3}δ₁²,       δ₁ = 4 Re ⨍X_k(x,x).

It is positive if and only if the largest eigenvalue of (−χ₀)𝒦 is below 1, where 𝒦 = (4/9)cρ^{−2/3} − v_C and χ₀ is the independent-particle response. Lattice-periodic changes, 2×2×2 k-points [float]:

| | exchange alone | with Hartree |
|---|---|---|
| fcc helium, 20 Ry | 0.260 | 0.060 |
| diamond, 20 Ry | 0.459 | 0.030 |
| fcc argon, 15 Ry | 0.275 | 0.113 |

So diamond has a wide margin in the second variation **even without the Hartree term**. What fails is the pointwise step: Lemma 2 lets all excitations interfere in phase at every x at once, and it prices them at the lowest empty level. Recovering D alone inside the pointwise argument would not repair this, since ρ_B and δ are different densities.

What a theorem for diamond would need:

1. a proved bound (−χ₀)𝒦 ≤ 1 − ε on all density changes: a finite matrix, a tail in G, and every k;
2. the same at every wave vector q if larger periods are to be covered;
3. a cubic remainder controlled by the gap, with ρ bounded below. Our diamond has ρ ≥ 0.0149 [float]; this was not needed above.

This would give a local theorem only. A global one for diamond is not in sight by this route: Theorem 1 misses by 1.4 Ry. We tried this step once, as planned, and stopped.

## 8. Without (S): residual and another density

**Theorem 4 [paper].** Let P_k be projectors with ⨍Tr P_k = N and ranges in the domain of H_k, H the operator of ρ_P, and R_k = Q_kH_kP_k. Assume (2) with τ/2 > 0 in place of 0 in both inequalities. Then E(P) − (2/τ)⨍‖R_k‖²_HS ≤ min E ≤ E(P).

*Proof.* The linear part in Lemma 1 gains 4Re⨍Tr R\*X ≥ −4rξ with r² = ⨍‖R‖²_HS and ξ² = ⨍‖X‖²_HS. As X\*X ≤ A and XX\* ≤ B, ξ² ≤ ½⨍Tr(A+B). The spare τ/2 gives τ⨍Tr(A+B) ≥ 2τξ². And 2τξ² − 4rξ ≥ −2r²/τ. ∎

The same holds in Theorem 3, with τ/2 spare per state. For the ranges that we use, trial frames polynomial in k, ‖R‖² is the quantity of [`gap-route.md`](gap-route.md), with the same quadrature.

**Another density s.** A certificate is made for the operator H[s] of a simple density s. Then H[ρ_P] = H[s] + W with W = V_H[ρ_P−s] − (4/3)c(ρ_P^{1/3} − s^{1/3}). Conditions (2) lose ‖W‖_∞, and ‖QH[ρ_P]P‖_HS ≤ ‖QH[s]P‖_HS + (½∫ρ_PW²)^{1/2} in the mean [paper]. A certificate also needs upper bounds of ρ_P^{1/3} and U_θ as potentials with few Fourier coefficients. Any larger function will do; how much margin that costs is not known. Near vacuum ρ^{1/3} has large derivatives, so a smooth majorant may cost more there.

## 9. Correlation and gradients

Let the exchange-correlation energy be ∫f(ρ), f = −cρ^{4/3} + e_c(ρ), f continuous, differentiable for ρ > 0. The proofs use only one fact: at each x, with a number c'(x),

    −[f(ρ') − f(ρ) − f'(ρ)(ρ'−ρ)] ≤ c'(x) ρ^{4/3} h(√(ρ'/ρ))       for all ρ' ≥ 0.             (5)

Then every theorem holds with c'(x) in place of c in the loss terms, while H contains the true f'(ρ) [paper]. For Theorem 2 use sup c'. By Taylor's formula (5) follows with constant c' from **−ρ^{2/3}f''(ρ) ≤ (4/9)c' for all ρ > 0**.

Write c' = c(1+q). First row: q from the second derivative at that density alone. Second row: the q that (5) needs at that ρ, which also sees lower densities [float; `correlation.py`]. ρ in the three crystals lies at r_s from about 0.6 to 8.5.

| r_s | 0.5 | 2 | 5 | 20 | 100 | 1000 |
|---|---|---|---|---|---|---|
| PW92, at the density | 0.022 | 0.071 | 0.144 | 0.327 | 0.566 | 0.797 |

| r_s | 0.5 | 1.5 | 3 | 5 | 8.5 | 20 | 100 | 1000 |
|---|---|---|---|---|---|---|---|---|
| PW92, for (5) | 0.028 | 0.070 | 0.120 | 0.172 | 0.240 | 0.366 | 0.598 | 0.812 |

- *High density:* −ρ^{2/3}e_c'' → 0, so correlation is harmless there.
- *Low density:* e_c has the same power ρ^{4/3} as exchange, and q grows towards a constant. Up to r_s = 10⁴ it stays below 0.90 for all three fits. So these fits are in the class, and vacuum stays harmless.
- VWN5 agrees with PW92 to 0.013 in these tables.
- **PZ81 is not covered as it stands.** Its two branches do not meet at r_s = 1 with the printed constants: ε_c jumps by 3.2·10⁻⁵ Ha. So f is not continuous. One needs adjusted constants or an allowance for the jump.

We did not run a crystal with correlation. For helium and argon the local margins are larger than the change we expect. The small margin of Theorem 3 for helium may not survive, because in the vacuum region c'² enters [estimate].

*GGA.* The argument does not go through as it stands. The energy density depends on ∇ρ_γ, and Lemma 2 has no counterpart for gradients: ∇ρ_γ contains products of an orbital with the gradient of another, which the kinetic energy bounds only after integration. The second variation has a term |∇δ|² with a coefficient that is singular where ρ is small. One would have to pay this term from the kinetic energy of B *and* of X, with weights that depend on x. We have no such inequality.

## 10. Literature

We did not find this certificate (a gap condition on a linear periodic operator that implies minimality for a non-convex Kohn–Sham energy, in the infinite basis and at all k). The search was short: eleven queries through one search tool, the last on 1 January 2027, in English, no MathSciNet or zbMATH. Read in part unless stated.

- **Liu, Wen, Wang, Ulbrich and Yuan (2014)**, [arXiv 1402.5052](https://arxiv.org/abs/1402.5052): the nearest. In a discretised Kohn–Sham model with exchange they use a scalar inequality of the same kind (the cancellation of ρ^{−2/3}). They prove that a local or global *minimiser* is a solution of the Kohn–Sham equation with the lowest levels filled, if the gap is large enough. That is the other direction: minimiser ⇒ equation, where ours is equation and gap ⇒ minimiser. They call their gap assumption "very stringent". The exact text of their Theorem 2.8 was cut off in the copy we had, so its constants are not compared here. **The pointwise step must be credited to this line of work.**
- Liu, Wang, Wen and Yuan (2013), [arXiv 1302.6022](https://arxiv.org/abs/1302.6022): an energy decrease per SCF step from a large gap (excerpt).
- Cancès, Chakir and Maday, [arXiv 1003.1612](https://arxiv.org/abs/1003.1612), and Chen et al., [arXiv 1108.1891](https://arxiv.org/abs/1108.1891): a priori error analysis of plane-wave Kohn–Sham LDA. Coercivity of the second variation at a minimiser is *assumed*; section 7 is that condition.
- Anantharaman and Cancès (2009), Ann. IHP (C) 26, 2425: existence for LDA and GGA-type models.
- Symmetry breaking, which a global certificate has to exclude: Ricaud, [arXiv 1703.07284](https://arxiv.org/abs/1703.07284) (periodic Thomas–Fermi–Dirac–von Weizsäcker, period breaks for a large Dirac constant); [arXiv 1902.03497](https://arxiv.org/abs/1902.03497) (stretched H₂ with Dirac exchange); Gontier and Lewin, [arXiv 1812.07679](https://arxiv.org/abs/1812.07679) (spin, Hartree–Fock gas). They show that the hypotheses cannot be dropped.
- Prodan, [arXiv cond-mat/0502065](https://arxiv.org/abs/cond-mat/0502065): several solutions of Kohn–Sham equations.
- Convex case, residual over gap: Bordignon et al. (2025), [arXiv 2409.11769](https://arxiv.org/abs/2409.11769). Theorem 4 is that step with a changed gap.
- Wang and Yang (2026), [arXiv 2612.27284](https://arxiv.org/abs/2612.27284): LDA silicon energy near one solution of a discrete model; see [`prior-art-gap-route.md`](prior-art-gap-route.md#3-wang-and-yang-again-1-january-2027). Since their energy identity also works without convexity, it has to be compared with Lemma 1 before anything is published.
- Kinetic inequalities: Frank, Gontier and Lewin, [arXiv 2010.02981](https://arxiv.org/abs/2010.02981); Frank, Hundertmark, Jex and Nam, J. Eur. Math. Soc. 23, 2583 (2021), [arXiv 1808.09017](https://arxiv.org/abs/1808.09017).

*Queries (by topic):* Lieb–Thirring constants; symmetry breaking in Kohn–Sham LDA; second-order conditions in Kohn–Sham; spin symmetry breaking in the Hartree–Fock gas; periodic TFDW symmetry breaking; certified global minimum of LDA; uniqueness of the Kohn–Sham ground state; periodic Lieb–Thirring for density matrices; sufficient condition for a global minimiser of a non-convex Kohn–Sham energy. Two more, on the theorem of Liu et al. and on nonlinear eigenvector problems, found nothing nearer.

## 11. Attack

The three weakest points, worst first.

1. **The one positive global result is narrow.** Theorem 3 for helium has a margin of about 0.08 Ry in floats, decreasing with the cutoff so far (0.092 at 20 Ry, 0.078 at 30 Ry), on 64 k-points. ā uses the largest value of P_k(x,x)/ρ(x), which was M = 4.0 at 20 Ry and 6.9 at 30 Ry and is **not converged**. It comes from points where ρ is small and a few k dominate. An error-controlled version may need most of the margin. It also covers only closed-shell states with the period of the lattice; the theorem that covers the rest fails.
2. **Imported constant.** Theorems 1 and 3 stand on the Lieb–Thirring constant 1.456 and on its validity per cell for periodic operators. We used their statements and did not check their proofs. With a worse constant K the vacuum term c²/(4θK) grows in proportion, and the margin of Theorem 3 shrinks [not computed how fast]. Theorem 2 does not use this.
3. **(S) and one reader.** The proofs were written by one of us in one pass. The random tests check Lemmas 1 to 3 (2,000 finite-dimensional states, mixed, pure, near, aligned with one point, empty and full, with the rank depending on k and one or two spins; largest violation 7·10⁻¹⁴). They do not test the kinetic inequality, the constant L, the filling argument or the passage to infinite dimension. The places to read hardest are Lemma 2 for general γ, and the constant L.

What may be said: "for LDA exchange there is a sufficient condition for a minimum in terms of linear periodic operators; in floats the local one holds for helium and argon and not for diamond". What may not: that any crystal's LDA energy is bounded from below by us, or that helium's ground state is known to keep its symmetry.

**Next, if this is pursued:** certify the *local* condition for argon or helium with the machinery of Lemmas 6 and 7. The margins are 0.30 and 0.86 Ry against 0.13 Ry for the gap proved in Theorem 11, and only a majorant of ρ^{1/3} is missing. This proves a strict local minimum for a model with exchange. To obtain an energy bound one needs Theorem 3 or 4.
