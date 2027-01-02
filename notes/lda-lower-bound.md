# A lower bound for a crystal with LDA exchange, without convexity

*Status, 2 January 2027: the theorems are paper proofs by one of us. Another of us read them by hand and missed the errors that are now repaired. Then another model (Codex, gpt-6.3-astra, effort xhigh) attacked the note blind: [its report](../experiments/lda_modified_gap/attack.md). The four energy bounds (Theorems 1, 3 and 4 and the corollary) and the local Theorem 2 survive, several with a hypothesis that had not been stated. One claim was false: that finitely many n always suffice for Theorem 3 (section 5). Neither reading checked the imported kinetic constant or the floats, and nothing is in Lean. The hypotheses are checked only in floats, at small cutoffs and few k-points, so **no crystal is certified here**. Labels: [paper] proved on paper, [tested] tried on random states, [float] computed without error control, [conjecture].*

**Answer.** The sketch we started from becomes a theorem. A projector P that fills the levels below one number ν, for the operator of its own density, is a minimiser if two linear periodic operators keep a sign at every k. The basis is infinite and the energy need not be convex.

| among which states is P a minimiser | hypothesis | fcc helium | fcc argon | diamond |
|---|---|---|---|---|
| near P, same period (Theorem 2) | gap left after (8/9)cρ^{1/3} is taken off the empty states | holds, margin +0.86 Ry | holds, +0.30 Ry | **fails, −0.34 Ry** |
| all states, same period, closed shell (Theorem 3) | the same with a price for kinetic energy, for each number n of excited pairs | holds, +0.08 Ry | fails, −0.31 Ry | not run; Theorem 1 misses by 1.4 Ry |
| all states, any supercell, collinear spin (Theorem 1) | one linear condition for all n | fails, −0.16 Ry | fails, −0.41 Ry | fails, −1.42 Ry |

All margins are [float]. Those of Theorems 1 and 3 use an imported kinetic constant. With the smaller one proved in section 3, helium fails Theorem 3 too (−0.22 Ry). A failed condition does not say that P is not the minimiser. For diamond the second variation is positive in floats on lattice-periodic changes (section 7), so there the pointwise estimate is too crude.

## 1. Model

Hartree units. Λ is the lattice, Ω the volume of the cell, ⨍ the mean over the zone. A state is a measurable family γ = (γ_k) of operators on L²(cell) with 0 ≤ γ_k ≤ 1, ⨍Tr γ_k = N and finite kinetic energy. Its density is ρ_γ(x) = 2⨍γ_k(x,x). With T_k = ½|G+k|²,

    E(γ) = 2⨍Tr[(T_k + V_k)γ_k] + ½D(ρ_γ,ρ_γ) − c∫ρ_γ^{4/3},      c = (3/4)(3/π)^{1/3} = 0.7386.

V_k is self-adjoint, measurable in k, with sup_k ‖V_k‖ < ∞ (a local pseudopotential plus separable projectors). Boundedness at each k alone would not do: a coefficient 1/|k₁| on one empty plane wave gives a state of finite kinetic and infinite total energy. D is the periodic Coulomb form without G = 0. So this is definition (C) of [`theorems.md`](theorems.md) in Hartree, plus exchange. The model is **periodic and spin-unpolarised**, except where supercells or spin are named. There is no correlation before section 9.

**P** = (P_k) is a family of projectors with ⨍Tr P_k = N, density ρ and Q = 1 − P. Put H = T + V + V_H[ρ] − (4/3)cρ^{1/3}.

**Hypothesis (S).** P_k is the spectral projector of H_k below ν, one ν for all k. It makes P self-consistent. Section 8 removes it.

*Traces.* Tr Hγ means the value of the form. Under (S), and with the bound on V_k uniform in k, ρ is a sum over finitely many bands of H, whose eigenfunctions are bounded in H² uniformly in k. So ρ is continuous, and ρ, ρ^{1/3} and V_H[ρ] are bounded. All terms below are then finite for every state.

## 2. The identity and the density range

Write A = P − PγP, B = QγQ, X = QγP, δ = ρ_γ − ρ, and ρ_A, ρ_B for the densities of A and B with the factor 2.

**Lemma 1 [paper, tested].** A, B ≥ 0, and ⨍Tr A = ⨍Tr B =: n. With h(s) = s^{8/3} − (4/3)s² + 1/3 and s = √(ρ_γ/ρ),

    E(γ) − E(P) = 2⨍Tr[(H−ν)B] + 2⨍Tr[(ν−H)A] + ½D(δ,δ) − ∫ cρ^{4/3} h(s).          (1)

*Proof.* The Hartree term is quadratic. The exchange term minus its linear part is −c[ρ_γ^{4/3} − ρ^{4/3} − (4/3)ρ^{1/3}δ] = −cρ^{4/3}h(s), since ρ^{1/3}ρ_γ = ρ^{4/3}s². The linear part is 2⨍Tr H(γ−P). H has no block between P and Q, so this is 2⨍Tr HB − 2⨍Tr HA. Since ⨍Tr(γ−P) = 0, the two zone means of the traces agree, and ν·2n may be added and taken off. Where ρ = 0 the integrand is read as cρ_γ^{4/3}. ∎

Only the *zone means* of the traces agree. At a single k, Tr A_k ≠ Tr B_k in general. That is why ν must not depend on k: every empty level must lie above every occupied one, also between different k.

**Lemma 2 [paper, tested].** At almost every x of the cell, |√(ρ−ρ_A) − √ρ_B| ≤ √ρ_γ ≤ √(ρ−ρ_A) + √ρ_B. Where ρ > 0, with a = ρ_A/ρ ∈ [0,1] and b = ρ_B/ρ, this is |√(1−a) − √b| ≤ s ≤ √(1−a) + √b. Where ρ = 0, ρ_A = 0 and ρ_γ = ρ_B.

*Proof.* Fix an orthonormal basis e_j of L²(cell) and put z_{kj} = √γ_k e_j. For almost every x let f be the family (√2 (P_k z_{kj})(x))_{k,j} and g the family (√2 (Q_k z_{kj})(x))_{k,j}, in L² of the zone (with the mean) with values in ℓ². Since Σ_j |P z_{kj}⟩⟨P z_{kj}| = PγP, ‖f‖² is the density of PγP, which is ρ − ρ_A. In the same way ‖g‖² = ρ_B and ‖f+g‖² = ρ_γ. This is the triangle inequality. ∎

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

**Kinetic inequality.** K∫_cell ρ_B^{5/3} ≤ 2⨍Tr T B for 0 ≤ B ≤ 1, with K = (3/10)(3π²)^{2/3}·1.456^{−2/3} ≥ 2.2350 Ha. This is the Lieb–Thirring inequality per cell for periodic operators. It has the same constant as in the whole space (Frank, Gontier and Lewin, arXiv:2010.02981, Theorem 1.1), and 1.456 is the factor of Frank, Hundertmark, Jex and Nam (2021), arXiv:1808.09017. Both are **imported, not proved here**. There is no correction for the mean on a torus, because all k are averaged. At one fixed k such an inequality is false: at k = 0 the constant function has no kinetic energy.

### A smaller constant with a proof

**Lemma 4 [paper, tested].** The kinetic inequality holds with K_weak = (3/7)·(3/10)(3π²)^{2/3} ≥ 1.2305 Ha, for every period.

The method is that of Rumin (2011), [arXiv 1008.1674](https://arxiv.org/abs/1008.1674), section 3.1: split the state at an energy and integrate over the energy. It is not ours, and neither is the constant: the factor d/(d+4), 3/7 in three dimensions, is the one that Frank et al. (2021) attribute to this proof. We write it out for a mean over the zone.

*Proof.* Let Π_E be the projector on T_k ≤ E, and C₀ = 2^{3/2}/(3π²). Split the columns √B_k e_j of Lemma 2 (with their factor √2) by Π_E and 1 − Π_E. Because B ≤ 1, the low part has at x a squared norm of at most the density of Π_E. Averaged over the whole zone, the sum over G becomes an integral over all wave vectors p:

    2⨍Π_E(x,x) = 2(2π)^{−3}|{p : ½|p|² ≤ E}| = 2(2π)^{−3}(4π/3)(2E)^{3/2} = C₀E^{3/2}.

The 2 is the spin factor in ρ_B. By the triangle inequality the high part, whose squared norm is the density of (1−Π_E)B(1−Π_E), has squared norm at least (√ρ_B − √C₀ E^{3/4})₊². Integrate over x and E. On the left ∫₀^∞ 1(T > E) dE = T gives 2⨍Tr TB. On the right put E = z(ρ_B/C₀)^{2/3}:

    2⨍Tr TB ≥ C₀^{−2/3}∫ρ_B^{5/3} · ∫₀¹(1 − z^{3/4})² dz,      ∫₀¹(1 − z^{3/4})² dz = 1 − 8/7 + 2/5 = 9/35.

And (9/35)C₀^{−2/3} = (9/35)(3π²)^{2/3}/2 = (3/7)(3/10)(3π²)^{2/3}. ∎

With K_weak in place of K, Theorems 1 and 3, the corollary and Theorem 4 rest on no imported constant. The price is a larger U_θ: c²/(4K_weak) ≤ 0.1109 in place of 0.0611. For helium that is too much: the margin of Theorem 3 becomes negative (section 6).

### The theorem

For a share 0 < θ ≤ 1 put σ(x) = θKρ(x)^{1/3}/c, w(σ) = sup_{t>0}[h(1+t)/t² − σt^{4/3}] and

    U_θ = cρ^{1/3}w(σ),      (8/9)cρ^{1/3} ≤ U_θ ≤ (8/9)cρ^{1/3} + c²/(4θK),      c²/(4K) ≤ 0.0611.

In vacuum U_θ = c²/(4θK). The upper bound is Lemma 3 with cρ_B^{4/3} ≤ θKρ_B^{5/3} + c²ρ_B/(4θK).

**Theorem 1 [paper].** Assume (S), and that for some θ, at every k,

    Q(H − ν − θT − U_θ)Q ≥ 0      and      P(ν − H − ⅓cρ^{1/3})P ≥ 0.                    (2)

Then E(P) = min E. This also holds against all states of every supercell (energy per cell), and against collinear spin-polarised states with exchange energy −2^{1/3}c Σ_σ∫ρ_σ^{4/3} and only the total number of electrons fixed.

*Proof.* By definition of w, h(1+t) ≤ w t² + σt^{10/3}, and cρ^{4/3}σt^{10/3} = θKρ_B^{5/3}. Since h(1+t) ≥ (8/9)t², Lemma 3 gives in both cases

    cρ^{4/3}h(s) ≤ U_θρ_B + ⅓cρ^{1/3}ρ_A + θKρ_B^{5/3}.

Put this into (1), use the kinetic inequality and drop D ≥ 0. Then E(γ) − E(P) is at least 2⨍Tr[(H−ν−θT−U_θ)B] + 2⨍Tr[(ν−H−⅓cρ^{1/3})A] ≥ 0.

*Supercell.* P, H and (2) fold into the smaller zone unchanged, and the kinetic inequality holds for every period. *Spin.* For each spin use the same steps with ρ/2 for ρ. The exchange constant becomes 2^{1/3}c and the kinetic one 2^{2/3}K, so 2^{1/3}c(ρ/2)^{1/3} = cρ^{1/3} and σ is unchanged. The traces agree only after summing over spin, which is enough for one ν. ∎

**Corollary (what a failed certificate still gives) [paper].** Assume QHP = 0, for example (S) at some threshold. Let M_Q and M_P be the operators in (2) on the ranges of Q and P, evaluated with any real number ν, which need not be that threshold. For θ < 1, E(P) ≥ min E ≥ E(P) − 2⨍Tr(M_Q)₋ − 2⨍Tr(M_P)₋. At each k the negative parts have finite rank, bounded uniformly in k. (On the direct integral over k the rank is in general infinite.)

*Proof.* QHP = 0 gives (1), and ν drops out of it. The proof of Theorem 1 then ends with 2⨍Tr M_Q B + 2⨍Tr M_P A, and Tr MC ≥ −Tr M₋ for 0 ≤ C ≤ 1. Since the potentials are bounded, M_Q ≥ (1−θ)QTQ − C₁, so it has at most as many negative levels as T_k has below C₁/(1−θ). Without QHP = 0 the statement is false: turning P by a small angle ε towards an empty state that H couples to it with −r changes the energy by −4rε + O(ε²), and the right side does not see r. ∎

Non-collinear spin is not treated.

## 4. Theorem 2: a local minimum with an explicit neighbourhood

Assume (S), ρ(x) > 0 at every x (ρ is continuous, so it has a positive minimum and M below is finite; if only ρ > 0 almost everywhere is known, assume M < ∞), and numbers κ > 0, κ_P ≥ 0, β ≥ 0 with, at every k,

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

The neighbourhood is small: for fcc helium (cutoff 30 Ry) n₀ ≈ 0.0012 pairs per cell [float; `study.py radius`]. In a supercell of L³ cells M does not grow: the folded P has the ratio 2P(x,x)/ρ(x) averaged over L³ of the old k, so M_sc ≤ M. What grows is the number of holes per supercell, L³n at n holes per primitive cell. (4) limits the number per supercell, so the radius per primitive cell shrinks like 1/L³. That is a limit of the method: a localised excitation is small per cell but not small where it sits. The local *condition* (3) is the same for all supercells.

## 5. Theorem 3: a global condition for each number of excited pairs

Theorem 1 pays ⅓cρ^{1/3} on the occupied states even when few electrons move. For small a less is needed. If b = 0 the loss is (1−a)^{4/3} − 1 + 4a/3 ≤ a²/3, quadratic in a. If ub is charged for the empty part with a fixed u > 8/9, the rest is at most a²/3 + 16a²/(9(u − 8/9)). At u = 8/9 it is not quadratic: for b = a and s = √(1−a) − √a it is (32/81)a^{3/2} + O(a²).

For n ∈ (0,N] let ā(x;n) be the integral of k ↦ 2P_k(x,x)/ρ(x) over the share min(n,1) of the zone where it is largest. Then a ≤ ā, because A_k ≤ min(1, Tr A_k)P_k. For u ≥ 8/9 put

    v(u,ā) = sup{ (h(s) − ub)/a : 0 < a ≤ ā, b ≥ 0, s ≥ |√(1−a) − √b|, s ≤ 1 } ∈ [0, ⅓].

For a share θ let u(x) ≥ w(σ(x)) be measurable with ucρ^{1/3} bounded. Where ρ = 0 the product ucρ^{1/3} is read as a number ≥ c²/(4θK), and v cρ^{1/3} as 0. Let F_B(n) be the infimum of ⨍Tr(H − θT − ucρ^{1/3})C over 0 ≤ C ≤ Q with ⨍Tr C = n and finite kinetic energy. This fills the lowest levels with n states per cell. Let F_A(n) be the supremum of ⨍Tr(H + v(u,ā(·;n))cρ^{1/3})C over 0 ≤ C ≤ P with ⨍Tr C = n, which fills the highest. For θ = 1 the infimum need not be attained.

**Theorem 3 [paper].** If (S) holds and for every n ∈ (0,N] some θ, u give G(n) = F_B(n) − F_A(n) ≥ 0, then E(P) = min E among all Λ-periodic closed-shell states. In any case min E ≥ E(P) + 2 min(0, inf_n G(n)).

*Proof.* As in Theorem 1, with h(s) ≤ ub + va for s ≤ 1. Where ρ = 0 the loss is cρ_B^{4/3} ≤ θKρ_B^{5/3} + c²ρ_B/(4θK). The two traces are bounded by F_B and F_A, since 0 ≤ B ≤ Q, 0 ≤ A ≤ P and both have zone mean n. ∎

*A test with finitely many n [paper].* It is sufficient, but it can fail although G(n) > 0 for every n > 0. (An earlier version said that finitely many n are always enough. That is false.) On [n₁,n₂] freeze all prices at the right end: θ, u and v(u,ā(·;n₂)). Let G̃(n) be the difference of the two fillings with these fixed operators. F_B is convex in n, F_A is concave and G̃(0) = 0, so the quotient G̃(n)/n does not decrease. ā and v do not decrease in n, so for n ≤ n₂ the true price of the occupied states is not larger than the frozen one. Hence

- for n₁ > 0, G̃(n₁) ≥ 0 proves G ≥ 0 on [n₁,n₂];
- for n₁ = 0 the test is on the limit of the **quotient**: lim_{n→0} G̃(n)/n = (lowest level of the frozen empty operator) − (highest level of the frozen occupied one), over all k. If it is ≥ 0, then G ≥ 0 on (0,n₂]. G̃(0) = 0 says nothing.

If finitely many such intervals cover (0,N], the hypothesis of Theorem 3 is proved.

*When no such cover exists.* Unit cubic cell, N = 1, P_k the projector on the constant function. So ρ = 2, d = cρ^{1/3} is constant and ā = n. Write U(θ) for the constant U_θ. Let q = (2π,0,0), T_q = ½|k+q|², t₀ = π²/2 its minimum over the zone (at the face centre k = (−π,0,0)), y = (k₁+π)/2π ∈ [0,1], and θ\* a minimiser of θt₀ + U(θ) on (0,1]. Choose V so that H is diagonal in plane waves, with H₀ = 0, H_q = θ\*T_q + U(θ\*) + 3d√y, and H_G = T_G + const, high enough, for the other G. Then (S) holds. With θ\* and u = w, F_B(n) = ∫₀ⁿ3d√y dy = 2dn^{3/2}, and F_A(n) = n d v(u,n) ≤ (4/3)dn^{3/2} by (6) below. So G(n) > 0 for every n > 0. Now freeze at any n₂ > 0. For every θ and u the plane wave q near the face centre puts the empty edge at or below (θ\*−θ)t₀ + U(θ\*) − U(θ) ≤ 0, while the occupied edge is > 0, because v(u,n₂) ≥ J(n₂)/n₂ > 0. Every first interval fails. The edge gap in the limit n → 0 is zero here, and that is the cause.

*When one does exist.* Let M < ∞. Assume (i) for some θ, u the edge gap without a price on the occupied states is strict: lowest level of Q(H − θT − ucρ^{1/3})Q > highest level of PHP; (ii) for every n ∈ (0,N] some θ, u (with bounded prices, as above) give G(n) > 0. Then finitely many intervals suffice. *Proof.* For u ≥ 8/9 and 0 < z ≤ 1,

    J(z)/z ≤ v(u,z) ≤ (4/3)√z,      J(z) = (1−z)^{4/3} − 1 + 4z/3 > 0.                    (6)

On the left take a = z, b = 0. On the right it is enough to take s = |√(1−a) − t|, t = √b. With y = 1−s and e = 1−√(1−a) ≤ a, t ≥ |y−e|. As h''' ≥ 80/27 on (0,1], h(s) − ut² ≤ (8/9)y² − (40/81)y³ − (8/9)(y−e)² ≤ (16/9)ay − (40/81)y³ ≤ (32/27)√(6/5) a^{3/2} < (4/3)a^{3/2}. By (6) and ā ≤ Mn, the frozen price on (0,n₂] is at most (4/3)√(Mn₂) sup cρ^{1/3}, so by (i) the first interval passes if n₂ is small. At a later n, F_B and F_A with fixed prices are continuous in n. ā(x;·) is Lipschitz with constant M and ā ≥ min(n,1), and there v(u,·) is continuous uniformly in u. So the strict test at n still passes with prices frozen slightly to the right and tested slightly to the left. Compactness of the remaining interval finishes. ∎

The program makes this test on its k-grid, with n₁ = 10⁻⁹N in place of the limit. For helium the saved output has a strict margin on its first interval (0, 0.01]: +0.111 Ry at 20 Ry, +0.110 with the finer k-grid and +0.097 at 30 Ry [float]. So (i) holds there in floats, on those k-points.

**Limits.** In a supercell of L³ cells, with n still counted per primitive cell, ā is at most min(1, L³Mn), and can be smaller. For large L one is led back to Theorem 1 in this sense [paper]: if the hypothesis of Theorem 3 holds for all n in arbitrarily large supercells, then (2) holds at almost every k for some θ > 0 and some ν. Conversely (2) suffices at every size. *Proof.* Test one hole per supercell, n = L^{−3}. There ā = 1 and v = ⅓, and u = w is the best choice, so the fillings are those of the operators of Theorem 1 in the primitive cell. Scale any two fixed trial states for the empty and the occupied side down to this n: the energy per particle of the first is at least that of the second. Pass to a limit θ > 0 of the shares. It is not 0, since U_θ ≥ c²/(4θK) − (4/3)cρ^{1/3}. So the two edges are separated, and ν lies between them. ∎ At a fixed n > 0 the condition remains one on integrated fillings, which is weaker than (2). With spin polarisation the numbers excited in the two spin channels are free, and ā would be needed for each. Neither is covered. So for helium we do *not* exclude, even in floats, a broken symmetry with a larger period or with spin.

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

**Helium with the proved kinetic constant.** Theorem 3 at 20 Ry and 4×4×4, with K_weak of Lemma 4 in place of the imported K: the margin is **−0.222 Ry** instead of +0.092. It fails at every n tested, from −0.207 Ry as n → 0 to −0.067 Ry at n = 1. The best share is now 0.25 to 0.30, inside the range tried (0.16 to 0.35). We had expected about −0.25 Ry, written down before the run. So the positive result for helium depends on the imported constant.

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

The same holds for Theorem 3 if G(n) ≥ τn for every n ∈ (0,N], where F_B and F_A use the compressions of H to the ranges of Q and P: then E(γ) − E(P) ≥ 2τn − 4rξ with ξ² ≤ n, which is ≥ −2r²/τ. Here n holes *and* n particles are counted, so this is a spare of τ/2 for each hole and τ/2 for each particle. A spare of τ/2 per pair gives half of that and the error 4r²/τ. For the ranges that we use, trial frames polynomial in k, ‖R‖² is the quantity of [`gap-route.md`](gap-route.md), with the same quadrature.

**Another density s.** A certificate is made for the operator H[s] of a simple density s. Then H[ρ_P] = H[s] + W with W = V_H[ρ_P−s] − (4/3)c(ρ_P^{1/3} − s^{1/3}). Each of the conditions (2) loses at most ‖W‖_∞, provided that the penalty potentials U_θ and ⅓cρ^{1/3} in the test are already those of ρ_P or upper bounds of them. If they were computed from s, the first loses in addition sup(U_θ[ρ_P] − U_θ[s])₊ and the second sup ⅓c(ρ_P^{1/3} − s^{1/3})₊. And ‖QH[ρ_P]P‖_HS ≤ ‖QH[s]P‖_HS + (½∫ρ_PW²)^{1/2} in the mean [paper]. A certificate also needs upper bounds of ρ_P^{1/3} and U_θ as potentials with few Fourier coefficients. Any larger function will do; how much margin that costs is not known. Near vacuum ρ^{1/3} has large derivatives, so a smooth majorant may cost more there.

## 9. Correlation and gradients

Let the exchange-correlation energy be ∫f(ρ), f = −cρ^{4/3} + e_c(ρ), f continuous, differentiable for ρ > 0. The proofs use only one fact: at each x, with a number c'(x),

    −[f(ρ') − f(ρ) − f'(ρ)(ρ'−ρ)] ≤ c'(x) ρ^{4/3} h(√(ρ'/ρ))       for all ρ' ≥ 0.             (5)

Where the reference density is 0 this needs a finite slope: a number p₀, used as f'(0) in H, with f(ρ') ≥ f(0) + p₀ρ' − c'ρ'^{4/3}. A bound on f'' for ρ > 0 does not give one (−cρ^{4/3} − √ρ has none). Then every theorem for closed shells holds with c'(x) in place of c in the loss terms, while H contains the true f'(ρ), if c' and f'(ρ) are bounded [paper]. The spin part of Theorem 1 does not follow from (5), because f at closed shells does not fix the energy of polarised states. It holds if the spin functional is ½Σ_σ f(2ρ_σ), by the same scaling. Exchange has this form. Another functional, such as PW92 with spin, needs its own bound. For Theorem 2 use sup c'. By Taylor's formula (5) follows with constant c' from **−ρ^{2/3}f''(ρ) ≤ (4/9)c' for all ρ > 0**.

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
- Kinetic inequalities: Frank, Gontier and Lewin, [arXiv 2010.02981](https://arxiv.org/abs/2010.02981); Frank, Hundertmark, Jex and Nam, J. Eur. Math. Soc. 23, 2583 (2021), [arXiv 1808.09017](https://arxiv.org/abs/1808.09017); for Lemma 4, Rumin (2011), Duke Math. J. 160, 567, [arXiv 1008.1674](https://arxiv.org/abs/1008.1674).

*Queries (by topic):* Lieb–Thirring constants; symmetry breaking in Kohn–Sham LDA; second-order conditions in Kohn–Sham; spin symmetry breaking in the Hartree–Fock gas; periodic TFDW symmetry breaking; certified global minimum of LDA; uniqueness of the Kohn–Sham ground state; periodic Lieb–Thirring for density matrices; sufficient condition for a global minimiser of a non-convex Kohn–Sham energy. Two more, on the theorem of Liu et al. and on nonlinear eigenvector problems, found nothing nearer.

## 11. Attack

The three weakest points, worst first.

1. **The one positive global result is narrow.** Theorem 3 for helium has a margin of about 0.08 Ry in floats, decreasing with the cutoff so far (0.092 at 20 Ry, 0.078 at 30 Ry), on 64 k-points. ā uses the largest value of P_k(x,x)/ρ(x), which was M = 4.0 at 20 Ry and 6.9 at 30 Ry and is **not converged**. It comes from points where ρ is small and a few k dominate. An error-controlled version may need most of the margin. It also covers only closed-shell states with the period of the lattice; the theorem that covers the rest fails.
2. **Imported constant.** Theorems 1 and 3 stand on the Lieb–Thirring constant 1.456 and on its validity per cell for periodic operators. We used their statements and did not check their proofs. With a worse constant K the vacuum term c²/(4θK) grows in proportion, and the margin of Theorem 3 shrinks. With the constant proved in Lemma 4, 0.55 of the imported one, helium's margin at 20 Ry goes from +0.092 to −0.222 Ry [float]. Theorem 2 does not use this.
3. **(S) and two readings.** The proofs were written by one of us in one pass. One of us then read them by hand and missed the points repaired on 2 January 2027. Another model (Codex, gpt-6.3-astra, effort xhigh) attacked the note blind, with only the note and `inequality.py` before it ([report](../experiments/lda_modified_gap/attack.md)). The four energy bounds survived. One claim was false (finitely many n always suffice), and so was the statement that M grows in a supercell. Several hypotheses had been left out. We derived again each step of the report that is used here. Neither reading checked the imported constant or the floats, and the repairs themselves have had no second reader. The random tests check Lemmas 1 to 3 (2,000 finite-dimensional states, mixed, pure, near, aligned with one point, empty and full, with the rank depending on k and one or two spins; largest violation 7·10⁻¹⁴). A separate test checks the number K_weak and its inequality on one finite model. Nothing tests the imported constant, the constant L, the filling argument or the passage to infinite dimension. The places to read hardest are Lemma 2 for general γ, and the constant L.

What may be said: "for LDA exchange there is a sufficient condition for a minimum in terms of linear periodic operators; in floats the local one holds for helium and argon and not for diamond". What may not: that any crystal's LDA energy is bounded from below by us, or that helium's ground state is known to keep its symmetry.

**Next, if this is pursued:** certify the *local* condition for argon or helium with the machinery of Lemmas 6 and 7. The margins are 0.30 and 0.86 Ry against 0.13 Ry for the gap proved in Theorem 11, and only a majorant of ρ^{1/3} is missing. This proves a strict local minimum for a model with exchange. To obtain an energy bound one needs Theorem 3 or 4.
