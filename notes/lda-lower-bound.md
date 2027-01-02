# A lower bound for a crystal with LDA exchange, without convexity

*Status, 2 January 2027. The theorems are paper proofs by one of us. Another model (Codex, gpt-6.3-astra, effort xhigh) attacked them blind twice: sections 1 to 11 as they were then ([first report](../experiments/lda_modified_gap/attack.md)), and later this whole note ([second report](../experiments/lda_modified_gap/attack2.md)). **What held in the second attack:** Theorems 1 to 7 and Lemmas 1 to 6 (Lemma 5 after its corner case was separated, Lemma 6 after a repair of the proof); no counterexample to them was found. **What was false:** five sentences around them, listed in section 11 and now corrected. Two earlier readings of ours had passed several of these faults, and the corrections have been read only by us. **Not decided by any attack:** the imported kinetic inequality and its constant (we have read the two statements, not checked their proofs; section 3), the claims about the literature, and the numbers for the crystals. Those are floats at small cutoffs and few k-points, so **no crystal is certified here**, and nothing is in Lean. Labels: [paper] proved on paper, [tested] tried on random states or checked by a program in `tests/`, [float] computed without error control, [conjecture].*

**Answer.** The sketch we started from becomes a theorem. A projector P that fills the levels below one number ν, for the operator of its own density, is a minimiser if two linear periodic operators keep a sign at every k. The basis is infinite and the energy need not be convex.

The table gives signs and bounds **found in finite searches** on small k-grids, with the plane-wave cutoff (Ry) in brackets, all [float]. Upper bounds are rounded up. "Fails" means: at the parameters tried. "Not tried" means that there is no run.

| among which states is P a minimiser | hypothesis | fcc helium | fcc argon | diamond | silicon |
|---|---|---|---|---|---|
| near P, same period (Theorem 2) | gap left after (8/9)cρ^{1/3} is taken off the empty states | holds, margin +0.86 Ry (30) | holds, +0.30 Ry (20) | **fails, −0.34 Ry** (25) | **fails, −0.35 Ry** (10) |
| near P, same period (Theorem 5) | the same with a weight for each band and k; F₀ < 1 needed | holds, F₀ ≤ 0.257 (30) | holds, ≤ 0.386 (20) | **holds, ≤ 0.549** (25) | **holds, ≤ 0.742** (16) |
| near P, a given larger period (Theorem 5) | the weights work between every two k | holds, F₀ ≤ 0.324 (20) | holds, ≤ 0.418 (15) | holds, ≤ 0.787 (15) | no weights found, best bound 1.346 (10) |
| all states, same period, closed shell (Theorem 3) | the same with a price for kinetic energy, for each number n of excited pairs | holds, +0.078 Ry (30), **only with the imported kinetic constant**; fails with the proved one, −0.222 Ry (20) | fails, −0.315 Ry (15) | not tried | not tried |
| all states, same period, closed shell (Theorem 7) | layers of the crystal's own levels, with weights; no kinetic constant is used | holds (20); at 30 fails for the levels tried, by less than 3% | fails (15, 20) | fails (15) | fails (10) |
| all states, any supercell, collinear spin (Theorem 1) | one linear condition for all n | fails, −0.16 Ry (30) | fails, −0.41 Ry (20) | fails, −1.42 Ry (25) | fails, −0.96 Ry (16) |

Theorems 1 and 3 are run with the imported constant of section 3 unless stated. A failed condition does not say that P is not the minimiser. **The first three rows speak only of states near P, and the neighbourhood is very small (section 15). They give no lower bound of the ground-state energy**, and a gap with all of them satisfied does not make P the global minimiser (section 14). For diamond and silicon we have no global statement.

Most of the idea is not ours. That a gap gives a global minimum without convexity, also in all supercells, is in Lemma 30 of Gontier, Lewin and Nazar (2021) for a small exchange constant (section 10).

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

**Kinetic inequality.** K∫_cell ρ_B^{5/3} ≤ 2⨍Tr T B for 0 ≤ B ≤ 1, with K = (3/10)(3π²)^{2/3}·1.456^{−2/3} ≥ 2.2350 Ha. This uses two statements, **imported, not proved here**. Let L be the best constant in Tr(−Δ−W)₋ ≤ L∫W^{5/2}, W ≥ 0, on the whole space without spin, and L^cl = 1/(15π²) its semiclassical value.

1. For every lattice and every periodic W ≥ 0 in L^{5/2} of the cell, ⨍Tr(−Δ_k−W)₋ ≤ L∫_cell W^{5/2} with the same L. This is Theorem 1.1 of Frank, Gontier and Lewin (2021), [arXiv:2010.02981](https://arxiv.org/abs/2010.02981), for traces per unit volume of periodic potentials, here multiplied by Ω. That paper gives the proof in outline.
2. L ≤ 1.456 L^cl. This is Theorem 1 of Frank, Hundertmark, Jex and Nam (2021), [arXiv:1808.09017](https://arxiv.org/abs/1808.09017), for every dimension.

We opened both papers and read these statements, not their proofs. Duality in W, with the factor 2 for spin and ½ in T, gives K. There is no correction for the mean on a torus, because all k are averaged. At one fixed k such an inequality is false: at k = 0 the constant function has no kinetic energy.

*What depends on it:* Theorems 1, 3 and 4 and the corollary when used with K, and so every number for Theorems 1 and 3 in this note that is not marked K_weak. Theorems 2, 5, 6 and 7 do not use it.

### A smaller constant with a proof

**Lemma 4 [paper, tested].** The kinetic inequality holds with K_weak = (3/7)·(3/10)(3π²)^{2/3} ≥ 1.2305 Ha, for every period.

The method is that of Rumin (2011), [arXiv 1008.1674](https://arxiv.org/abs/1008.1674), section 3.1: split the state at an energy and integrate over the energy. It is not ours, and neither is the constant: the factor d/(d+4), 3/7 in three dimensions, is the one that Frank et al. (2021) attribute to this proof. We write it out for a mean over the zone.

*Proof.* Let Π_E be the projector on T_k ≤ E, and C₀ = 2^{3/2}/(3π²). Split the columns √B_k e_j of Lemma 2 (with their factor √2) by Π_E and 1 − Π_E. Because B ≤ 1, the low part has at x a squared norm of at most the density of Π_E. Averaged over the whole zone, the sum over G becomes an integral over all wave vectors p:

    2⨍Π_E(x,x) = 2(2π)^{−3}|{p : ½|p|² ≤ E}| = 2(2π)^{−3}(4π/3)(2E)^{3/2} = C₀E^{3/2}.

The 2 is the spin factor in ρ_B. By the triangle inequality the high part, whose squared norm is the density of (1−Π_E)B(1−Π_E), has squared norm at least (√ρ_B − √C₀ E^{3/4})₊². Integrate over x and E. On the left ∫₀^∞ 1(T > E) dE = T gives 2⨍Tr TB. On the right put E = z(ρ_B/C₀)^{2/3}:

    2⨍Tr TB ≥ C₀^{−2/3}∫ρ_B^{5/3} · ∫₀¹(1 − z^{3/4})² dz,      ∫₀¹(1 − z^{3/4})² dz = 1 − 8/7 + 2/5 = 9/35.

And (9/35)C₀^{−2/3} = (9/35)(3π²)^{2/3}/2 = (3/7)(3/10)(3π²)^{2/3}. ∎

With K_weak in place of K, Theorems 1 and 3, the corollary and Theorem 4 import nothing. The price is a larger U_θ: c²/(4K_weak) ≤ 0.1109 in place of 0.0611. For helium that is too much: the margin of Theorem 3 becomes negative (section 6).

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

**Corollary (what a failed certificate still gives) [paper].** Assume QHP = 0, for example (S) at some threshold. Let M_Q and M_P be the operators in (2) on the ranges of Q and P, evaluated with any real number ν, which need not be that threshold. For θ < 1, E(P) ≥ min E ≥ E(P) − 2⨍Tr(M_Q)₋ − 2⨍Tr(M_P)₋. Under (S) the negative parts have finite rank at each k, bounded uniformly in k. (On the direct integral over k the rank is in general infinite.)

*Proof.* QHP = 0 gives (1), and ν drops out of it. The proof of Theorem 1 then ends with 2⨍Tr M_Q B + 2⨍Tr M_P A, and Tr MC ≥ −Tr M₋ for 0 ≤ C ≤ 1. Under (S) the potentials are bounded, so M_Q ≥ (1−θ)QTQ − C₁ has at most as many negative levels as T_k has below C₁/(1−θ), and M_P has at most rank P_k, which (S) bounds. ∎

*Two limits of it.* Under QHP = 0 alone the energy bound stays, but the rank of (M_P)₋ need not be bounded in k. On the unit cube with V = 0, split the zone into sets of measure 2^{−j−1}, j ≥ 1, and a rest. Fill the j waves (l,0,0), 1 ≤ l ≤ j, on the j-th set and none on the rest. Then N = 1, ρ = 2, the kinetic energy is finite, H is diagonal, and at ν = 0 the occupied test operator is P(cρ^{1/3} − T)P with all j levels negative. Without QHP = 0 the energy bound itself is false: turning P by a small angle ε towards an empty state that H couples to it with −r changes the energy by −4rε + O(ε²), and the right side does not see r.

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

The neighbourhood is small: for fcc helium (cutoff 30 Ry) n₀ ≈ 0.0012 pairs per cell [float; `study.py radius`]. In a supercell of L³ cells M does not grow: the folded P has the ratio 2P(x,x)/ρ(x) averaged over L³ of the old k, so M_sc ≤ M. What grows is the number of holes per supercell, L³n at n holes per primitive cell. The n in (4) is counted per supercell, so the radius per primitive cell shrinks like 1/L³. That is a limit of the method: a localised excitation is small per cell but not small where it sits. The local *condition* (3) is the same for all supercells.

## 5. Theorem 3: a global condition for each number of excited pairs

Theorem 1 pays ⅓cρ^{1/3} on the occupied states even when few electrons move. For small a less is needed. If b = 0 the loss is (1−a)^{4/3} − 1 + 4a/3 ≤ a²/3, quadratic in a. If ub is charged for the empty part with a fixed u > 8/9, the rest on the branch s ≤ 1 is at most a²/3 + 16a²/(9(u − 8/9)). (For s ≥ 1 no charge linear in b is enough, and the kinetic energy pays.) At u = 8/9 it is not quadratic: for b = a and s = √(1−a) − √a it is (32/81)a^{3/2} + O(a²).

For n ∈ (0,N] let ā(x;n) be the integral of k ↦ 2P_k(x,x)/ρ(x) over the share min(n,1) of the zone where it is largest. Then a ≤ ā, because A_k ≤ min(1, Tr A_k)P_k. For u ≥ 8/9 put

    v(u,ā) = sup{ (h(s) − ub)/a : 0 < a ≤ ā, b ≥ 0, s ≥ |√(1−a) − √b|, s ≤ 1 } ∈ [0, ⅓].

For a share θ let u(x) ≥ w(σ(x)) be measurable with ucρ^{1/3} bounded. Where ρ = 0 the product ucρ^{1/3} is read as a number ≥ c²/(4θK), and v cρ^{1/3} as 0. Let F_B(n) be the infimum of ⨍Tr(H − θT − ucρ^{1/3})C over 0 ≤ C ≤ Q with ⨍Tr C = n and finite kinetic energy. This fills the lowest levels with n states per cell. Let F_A(n) be the supremum of ⨍Tr(H + v(u,ā(·;n))cρ^{1/3})C over 0 ≤ C ≤ P with ⨍Tr C = n, which fills the highest. For θ = 1 the infimum need not be attained.

**Theorem 3 [paper].** If (S) holds and for every n ∈ (0,N] some θ, u give G(n) = F_B(n) − F_A(n) ≥ 0, then E(P) = min E among all Λ-periodic closed-shell states. Under (S) alone, min E ≥ E(P) + 2 min(0, inf_n G(n)).

*Proof.* As in Theorem 1, with h(s) ≤ ub + va for s ≤ 1. Where ρ = 0 the loss is cρ_B^{4/3} ≤ θKρ_B^{5/3} + c²ρ_B/(4θK). The two traces are bounded by F_B and F_A, since 0 ≤ B ≤ Q, 0 ≤ A ≤ P and both have zone mean n. ∎

*A test with finitely many n [paper].* It is sufficient, but it can fail although G(n) > 0 for every n > 0. (An earlier version said that finitely many n are always enough. That is false.) On [n₁,n₂] freeze all prices at the right end: θ, u and v(u,ā(·;n₂)). Let G̃(n) be the difference of the two fillings with these fixed operators. F_B is convex in n, F_A is concave and G̃(0) = 0, so the quotient G̃(n)/n does not decrease. ā and v do not decrease in n, so for n ≤ n₂ the true price of the occupied states is not larger than the frozen one. Hence

- for n₁ > 0, G̃(n₁) ≥ 0 proves G ≥ 0 on [n₁,n₂];
- for n₁ = 0 the test is on the limit of the **quotient**: lim_{n→0} G̃(n)/n = (lower edge of the frozen empty operator) − (upper edge of the frozen occupied one). The edges are the essential infimum and supremum over k: a level lowered on a null set of k does not count. They need not be attained. If the limit is ≥ 0, then G ≥ 0 on (0,n₂]. G̃(0) = 0 says nothing.

If finitely many such intervals cover (0,N], the hypothesis of Theorem 3 is proved.

*When no such cover exists.* Unit cubic cell, N = 1, P_k the projector on the constant function. So ρ = 2, d = cρ^{1/3} is constant and ā = n. Write U(θ) for the constant U_θ. Let q = (2π,0,0), T_q = ½|k+q|², t₀ = π²/2 its minimum over the zone (at the face centre k = (−π,0,0)), y = (k₁+π)/2π ∈ [0,1], and θ\* a minimiser of θt₀ + U(θ) on (0,1]. Choose V so that H is diagonal in plane waves, with H₀ = 0, H_q = θ\*T_q + U(θ\*) + 3d√y, and H_G = T_G + const, high enough, for the other G. Then (S) holds. With θ\* and u = w, F_B(n) = ∫₀ⁿ3d√y dy = 2dn^{3/2}, and F_A(n) = n d v(u,n) ≤ (4/3)dn^{3/2} by (6) below. So G(n) > 0 for every n > 0. Now freeze at any n₂ > 0. For every θ and u the plane wave q near the face centre puts the empty edge at or below (θ\*−θ)t₀ + U(θ\*) − U(θ) ≤ 0, while the occupied edge is > 0, because v(u,n₂) ≥ J(n₂)/n₂ > 0. Every first interval fails. The edge gap in the limit n → 0 is zero here, and that is the cause.

*When one does exist.* Let M < ∞. Assume (i) for some θ, u the gap between these edges, without a price on the occupied states, is strict: lower edge of Q(H − θT − ucρ^{1/3})Q > upper edge of PHP; (ii) for every n ∈ (0,N] some θ, u (with bounded prices, as above) give G(n) > 0. Then finitely many intervals suffice. *Proof.* For u ≥ 8/9 and 0 < z ≤ 1,

    J(z)/z ≤ v(u,z) ≤ (4/3)√z,      J(z) = (1−z)^{4/3} − 1 + 4z/3 > 0.                    (6)

On the left take a = z, b = 0. On the right it is enough to take s = |√(1−a) − t|, t = √b. With y = 1−s and e = 1−√(1−a) ≤ a, t ≥ |y−e|. As h''' ≥ 80/27 on (0,1], h(s) − ut² ≤ (8/9)y² − (40/81)y³ − (8/9)(y−e)² ≤ (16/9)ay − (40/81)y³ ≤ (32/27)√(6/5) a^{3/2} < (4/3)a^{3/2}. By (6) and ā ≤ Mn, the frozen price on (0,n₂] is at most (4/3)√(Mn₂) sup cρ^{1/3}, so by (i) the first interval passes if n₂ is small. At a later n, F_B and F_A with fixed prices are continuous in n. ā(x;·) is Lipschitz with constant M and ā ≥ min(n,1), and there v(u,·) is continuous uniformly in u. So the strict test at n still passes with prices frozen slightly to the right and tested slightly to the left. Compactness of the remaining interval finishes. ∎

The program makes this test on its k-grid, with n₁ = 10⁻⁹N in place of the limit. That is exact on the grid if 10⁻⁹N is below the capacity (the weight of the k-point) of both edge levels, for then the quotient is the difference of the two edges. In all our runs it is: the smallest weight is 1/64 or 1/216, and N ≤ 4. It says nothing about k between the grid points. For helium the saved output has a strict margin on its first interval (0, 0.01]: +0.111 Ry at 20 Ry, +0.110 with the finer k-grid and +0.097 at 30 Ry [float]. So (i) holds there in floats, on those k-points.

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

**Argon.** Theorem 3 fails for nearly every n: the margin is −0.15 Ry per pair as n → 0 and turns positive only above n ≈ 3.8 of N = 4. The theorem would give min E ≥ E(P) + 2 inf G. Twice the smallest G at the sampled n is −1.10 Ry per cell. With the frozen prices on each interval the program gets −1.17 Ry, which covers the n between the samples, but not the errors of cutoff and k-grid. So −1.17 Ry is an estimate, not a bound, and it is useless in size: the width proved for the model without exchange is 10⁻⁸ Ry. For argon this method gives a local condition only.

**Diamond.** The local condition fails by more than the gap itself. From 15 to 25 Ry the margin rose by 0.12 Ry, because the gap itself was not converged at 15 Ry (0.14 against 0.27). We expect the gap to end near 0.30 Ry, so the margin should stay below −0.3 Ry [estimate]. For fixed operators, a sample of k-points that contains the old one can only lower the margin. Our grids are each made self-consistent and are not nested, so this is no statement about the next run.

**Convergence.** The cutoffs are low for these pseudopotentials. Between the two cutoffs the local margin moved by 0.03 Ry for helium and by −0.02 Ry for argon, small against +0.86 and +0.30. Runs at 50, 40 and 30 Ry were started and stopped unfinished, for lack of computer time, so nothing is known above the cutoffs in the table. What we say about convergence here is expectation.

## 7. The Hartree term, and diamond

(1/2)D(δ,δ) is dropped in Theorems 1 to 3. We asked what is lost by this. Writing Δ for the energy differences between empty and occupied levels, the second variation at P on the off-diagonal part X is

    2⨍Σ Δ|X|² + ½D(δ₁,δ₁) − (2/9)c∫ρ^{−2/3}δ₁²,       δ₁ = 4 Re ⨍X_k(x,x).

If there is a gap and ρ has a positive minimum, it is positive for all X ≠ 0 if the largest eigenvalue of the symmetric operator (−χ₀)^{1/2}𝒦(−χ₀)^{1/2} is below 1, and only if that is ≤ 1. Here 𝒦 = (4/9)cρ^{−2/3} − v_C and χ₀ is the independent-particle response. ((−χ₀)𝒦 has the same nonzero spectrum but is not symmetric.) Largest eigenvalues for lattice-periodic changes, 2×2×2 k-points [float]:

| | exchange alone | with Hartree |
|---|---|---|
| fcc helium, 20 Ry | 0.260 | 0.060 |
| diamond, 20 Ry | 0.459 | 0.030 |
| fcc argon, 15 Ry | 0.275 | 0.113 |

So in this sample diamond has a wide margin in the second variation **even without the Hartree term**. This shows that Theorem 2 gives much away; it does not say how much is lost at which step. Two steps are wasteful: Lemma 2 lets all excitations interfere in phase at every x at once, and all are priced at the lowest empty level. Recovering D alone inside the pointwise argument would not repair this, since ρ_B and δ are different densities.

*Added 2 January 2027:* weights for each band and k repair this [float], and the positive second variation is itself enough for a local theorem (Theorems 5 and 6). Points 1 and 2 below are still needed for a proof about diamond; point 3 is settled on paper, without a lower bound of ρ.

What a theorem for diamond would need:

1. a proved bound 1 − ε for that largest eigenvalue, on all density changes: a finite matrix, a tail in G, and every k;
2. the same at every wave vector q if larger periods are to be covered;
3. a one-sided bound, by the gap, of what the loss exceeds its quadratic part, with ρ bounded below. Our diamond has ρ ≥ 0.0149 [float]; this was not needed above.

This would give a local theorem only. A global one for diamond is not in sight by this route: Theorem 1 misses by 1.4 Ry. Theorem 7 does not help either (section 15).

## 8. Without (S): residual and another density

**Theorem 4 [paper].** Let P_k be projectors with ⨍Tr P_k = N and ranges in the domain of H_k, H the operator of ρ_P, R_k = Q_kH_kP_k, and ⨍‖R_k‖²_HS < ∞. (Ranges in the domain at each k do not give this: the norms can grow without a square-integrable bound in k.) Assume (2) with τ/2 > 0 in place of 0 in both inequalities. Then E(P) − (2/τ)⨍‖R_k‖²_HS ≤ min E ≤ E(P).

*Proof.* The linear part in Lemma 1 gains 4Re⨍Tr R\*X ≥ −4rξ with r² = ⨍‖R‖²_HS and ξ² = ⨍‖X‖²_HS. As X\*X ≤ A and XX\* ≤ B, ξ² ≤ ½⨍Tr(A+B). The spare τ/2 gives τ⨍Tr(A+B) ≥ 2τξ². And 2τξ² − 4rξ ≥ −2r²/τ. ∎

The same holds for Theorem 3 if G(n) ≥ τn for every n ∈ (0,N], where F_B and F_A use the compressions of H to the ranges of Q and P: then E(γ) − E(P) ≥ 2τn − 4rξ with ξ² ≤ n, which is ≥ −2r²/τ. Here n holes *and* n particles are counted, so this is a spare of τ/2 for each hole and τ/2 for each particle. A spare of τ/2 per pair gives half of that and the error 4r²/τ. For the ranges that we use, trial frames polynomial in k, ‖R‖² is the quantity of [`gap-route.md`](gap-route.md), with the same quadrature.

**Another density s.** A certificate is made for the operator H[s] of a simple density s. Then H[ρ_P] = H[s] + W with W = V_H[ρ_P−s] − (4/3)c(ρ_P^{1/3} − s^{1/3}). Each of the conditions (2) loses at most ‖W‖_∞, provided that the penalty potentials U_θ and ⅓cρ^{1/3} in the test are already those of ρ_P or upper bounds of them. If they were computed from s, the first loses in addition sup(U_θ[ρ_P] − U_θ[s])₊ and the second sup ⅓c(ρ_P^{1/3} − s^{1/3})₊. And ‖QH[ρ_P]P‖_HS ≤ ‖QH[s]P‖_HS + (½∫ρ_PW²)^{1/2} in the mean [paper]. A certificate also needs upper bounds of ρ_P^{1/3} and U_θ as potentials with few Fourier coefficients. Any larger function will do; how much margin that costs is not known. Near vacuum ρ^{1/3} has large derivatives, so a smooth majorant may cost more there.

## 9. Correlation and gradients

Let the exchange-correlation energy be ∫f(ρ), f = −cρ^{4/3} + e_c(ρ), f continuous, differentiable for ρ > 0. The proofs use only one fact: at each x, with a number c'(x) ≥ 0,

    −[f(ρ') − f(ρ) − f'(ρ)(ρ'−ρ)] ≤ c'(x) ρ^{4/3} h(√(ρ'/ρ))       for all ρ' ≥ 0.             (5)

Where the reference density is 0 this needs a finite slope: a number p₀, used as f'(0) in H, with f(ρ') ≥ f(0) + p₀ρ' − c'ρ'^{4/3}. A bound on f'' for ρ > 0 does not give one (−cρ^{4/3} − √ρ has none). Then every theorem for closed shells holds with c'(x) in place of c in **all** loss terms, also in (8), (10) and the layer test below, while H contains the true f'(ρ) (p₀ in vacuum), if c' is measurable and c' and f'(ρ) are bounded [paper]. In (8) and (10) this is a majorant of the second derivative, not the second derivative itself. (5) bounds f from below only, so a state may have energy +∞ unless f grows at most like ρ³. The spin part of Theorem 1 does not follow from (5), because f at closed shells does not fix the energy of polarised states. It holds if the spin functional is ½Σ_σ f(2ρ_σ), by the same scaling. Exchange has this form. For any other spin dependence, such as that of PW92, it is undetermined here. For Theorem 2 use sup c'. By Taylor's formula (5) follows with constant c' from **−ρ^{2/3}f''(ρ) ≤ (4/9)c' for all ρ > 0**.

Write c' = c(1+q). First row: q from the second derivative at that density alone. Second row: the q that (5) needs at that ρ, which also sees lower densities [float; `correlation.py`]. ρ in the three crystals lies at r_s from about 0.6 to 8.5.

| r_s | 0.5 | 2 | 5 | 20 | 100 | 1000 |
|---|---|---|---|---|---|---|
| PW92, at the density | 0.022 | 0.071 | 0.144 | 0.327 | 0.566 | 0.797 |

| r_s | 0.5 | 1.5 | 3 | 5 | 8.5 | 20 | 100 | 1000 |
|---|---|---|---|---|---|---|---|---|
| PW92, for (5) | 0.028 | 0.070 | 0.120 | 0.172 | 0.240 | 0.366 | 0.598 | 0.812 |

- *High density:* −ρ^{2/3}e_c'' → 0, so correlation is harmless there.
- *Low density:* e_c has the same power ρ^{4/3} as exchange, and q grows towards a constant. At the sampled r_s, up to 10⁴, it stays below 0.90 for PW92 and VWN5, and for PZ81 on each branch. So the samples agree with (5) for PW92 and VWN5. They do not prove it on the whole half-line.
- VWN5 agrees with PW92 to 0.013 in these tables.
- **PZ81 is outside the class as it stands.** Its two branches do not meet at r_s = 1 with the printed constants: ε_c jumps by 3.2·10⁻⁵ Ha. So f is not continuous, and the sampled q says nothing about the jump. One needs adjusted constants or an allowance for the jump.

We did not run a crystal with correlation. For helium and argon the local margins are larger than the change we expect. The small margin of Theorem 3 for helium may not survive, because in the vacuum region c'² enters [estimate].

*GGA.* The argument does not go through as it stands. The energy density depends on ∇ρ_γ, and Lemma 2 has no counterpart for gradients: ∇ρ_γ contains products of an orbital with the gradient of another, which the kinetic energy bounds only after integration. For the usual functionals the second variation has a term |∇δ|² whose sign and size where ρ is small depend on the functional. One would have to pay this term from the kinetic energy of B *and* of X, with weights that depend on x. We have no such inequality.

## 10. Literature

**Two precedents, and what they already contain.**

- **Gontier, Lewin and Nazar (2021), [arXiv 2002.04963](https://arxiv.org/abs/2002.04963), Lemma 30 and its proof, equations (76) to (79)** [this part read]. Periodic Kohn–Sham model with −Δ, no spin, and Dirac exchange with constant c. If the model at c = 0 has a gap, then there is some c₂ > 0, not given as a number, so that for c < c₂ the minimiser is unique, is the projector on the levels below the gap, and is the same in every supercell. The proof writes the energy of any state relative to P as in our Lemma 1 (their (77)), cancels the part of the exchange remainder that is singular at low density, bounds what is left by min(ρ_Q², ρ_Q^{4/3}), and pays for it with the gap and a Lieb–Thirring inequality (their (78)).
- So the **main content of our Theorem 1** (aufbau and a gap that is large against the exchange ⇒ global minimum, no convexity, all supercells) **and the plan of its proof are already there**. What ours adds is bookkeeping: explicit constants, a condition on the given crystal in place of "c small enough", no lower bound of ρ, projectors, collinear spin and a class of correlation energies. Theorem 3 follows the same plan and adds a price that depends on n. Theorems 5 and 7 change how the same terms are paid.
- **Wang and Yang (2026), [arXiv 2612.27284](https://arxiv.org/abs/2612.27284), C41 to C43** [statements read, proofs not]. The source was opened again on 2 January 2027 (version of 22 December, pages 62 and 63). C42 says in words that the square root of a projected density is 1-Lipschitz in the projector difference. We read this as |√ρ' − √ρ|² ≤ density of (P'−P)², which for projectors is ρ_A + ρ_B. We have not seen its formal statement. **It is not our Lemma 2**, as an earlier version said, and ρ_B alone on the right would be false: where ρ' = 0 < ρ, as for two orbitals with disjoint supports, the left side is ρ and ρ_B = 0. Lemma 2 keeps the holes apart, |√(ρ−ρ_A) − √ρ_B| ≤ √ρ_γ ≤ √(ρ−ρ_A) + √ρ_B, also for mixed states. The triangle inequality is behind both. C41: the remainder of the linearised exchange *potential* is quadratic in √ρ' − √ρ at every density, with the best constant. C43 joins the two. They use this for a fixed point near a discrete solution and not for an energy inequality. Our Lemma 3 is the counterpart for the energy.
- Lemmas 4 and 6 are the method of Rumin (2011), as used by Frank, Hundertmark, Jex and Nam. Weighted Cauchy–Schwarz (a Schur test) is standard.

We did not find these conditions in checkable form, with explicit constants, for a pseudopotential crystal. The search was short: eleven queries through one search tool, the last on 1 January 2027, in English, no MathSciNet or zbMATH. Read in part unless stated.

- **Liu, Wen, Wang, Ulbrich and Yuan (2014)**, [arXiv 1402.5052](https://arxiv.org/abs/1402.5052). In a discretised Kohn–Sham model with exchange they use a scalar inequality of the same kind (the cancellation of ρ^{−2/3}). They prove that a local or global *minimiser* is a solution of the Kohn–Sham equation with the lowest levels filled, if the gap is large enough. That is the other direction: minimiser ⇒ equation, where ours is equation and a quantitative condition on the gap ⇒ minimiser. (A gap alone is not enough, not even locally: section 16.) They call their gap assumption "very stringent". The exact text of their Theorem 2.8 was cut off in the copy we had, so its constants are not compared here. **The pointwise step must be credited to this line of work** and to the two precedents above.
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

**The attack on the whole note (2 January 2027).** Codex, gpt-6.3-astra, effort xhigh, had the note without its account of earlier readings, and no network: [report](../experiments/lda_modified_gap/attack2.md). The seven theorems and six lemmas held. Five sentences were false:

1. that under QHP = 0 alone the negative parts in the corollary have bounded rank (section 3);
2. that the density bound C42 of another paper is our Lemma 2 (section 10);
3. that weights λ > 0 need no further condition (section 12);
4. that a gap and aufbau give a local minimum (sections 10 and 16);
5. that the shares of Theorem 7 must fall as k grows (section 15). Our own output for diamond and silicon already contradicted it.

Many other sentences lacked a hypothesis, a scope or a correct rounding. We derived again the steps behind the five corrections and the two scripts of the report, which are now exact tests with mutations (`tests/test_lda_attack2.py`). We did not derive again the whole report.

The weakest points of sections 1 to 9, worst first.

1. **The one positive global result of these sections is narrow.** Theorem 3 for helium has a margin of about 0.08 Ry in floats, decreasing with the cutoff so far (0.092 at 20 Ry, 0.078 at 30 Ry), on 64 k-points. ā uses the largest value of P_k(x,x)/ρ(x), which was M = 4.0 at 20 Ry and 6.9 at 30 Ry and is **not converged**. It comes from points where ρ is small and a few k dominate. An error-controlled version may need most of the margin. It also covers only closed-shell states with the period of the lattice; the theorem that covers the rest fails.
2. **Imported constant.** Theorems 1 and 3 stand on the Lieb–Thirring constant 1.456 and on its validity per cell for periodic operators. We have read both statements (section 3) and did not check their proofs. With a worse constant K the vacuum term c²/(4θK) grows in proportion, and the margin of Theorem 3 shrinks. With the constant proved in Lemma 4, 0.55 of the imported one, helium's margin at 20 Ry goes from +0.092 to −0.222 Ry [float]. Theorem 2 does not use this.
3. **The readings.** The proofs were written by one of us in one pass, and our own readings missed faults that both blind attacks found. The first attack, on sections 1 to 11 as they were then, found one false claim about Theorem 3 (finitely many n always suffice), a false one about M in supercells, and missing hypotheses ([report](../experiments/lda_modified_gap/attack.md)). No reading checked the imported constant or the crystal floats, and the last corrections have been read only by us. The random tests check Lemmas 1 to 3 (2,000 finite-dimensional states, mixed, pure, near, aligned with one point, empty and full, with the rank depending on k and one or two spins; largest violation 7·10⁻¹⁴). A separate test checks the number K_weak and its inequality on one finite model. Nothing tests the imported constant, the constant L, the filling argument or the passage to infinite dimension. The places to read hardest are Lemma 2 for general γ, and the constant L.

On sections 12 to 16:

4. **The local theorem covers very little.** For diamond the explicit n₀ of Theorem 5 is about 3·10⁻⁶ pairs per cell and for silicon 2·10⁻⁸. The condition is the useful part, and the radius is of no practical use.
5. **Weights are on a k-grid.** F₀ is a number of the discretised crystal. Between the grid points nothing is checked, and silicon's indirect gap on the grid (0.047 Ry) is not the smallest gap.
6. **Theorem 7 for helium** has little room at 20 Ry, its F grew with the cutoff, and at 30 Ry it just fails for the levels tried. It uses no kinetic constant, while Theorem 3 needs the imported one. So without an imported constant we have a global condition that holds in floats for helium at 20 Ry, and none at 30 Ry.

What may be said: "for LDA exchange there are sufficient conditions for a minimum in terms of linear periodic operators; in finite float searches the local one holds for helium and argon, and with weights also for diamond and silicon". What may not: that any crystal's LDA energy is bounded from below by us, that a gap alone gives the ground state or even a local minimum, or that helium's ground state is known to keep its symmetry.

**Next, if this is pursued:** certify the *local* condition for argon or helium with the machinery of Lemmas 6' and 7 of [`gap-route-general.md`](gap-route-general.md). The margins are 0.30 and 0.86 Ry against 0.13 Ry for the gap proved in Theorem 11 of [`theorems.md`](theorems.md), and only a majorant of ρ^{1/3} is missing. This proves a strict local minimum for a model with exchange. For diamond the simplest certificate is the weight λ_ik = direct gap, which needs one more majorant, of ρ^{−2/3}ρ_λ. An energy bound needs Theorem 3, 4 or 7, and for diamond and silicon some idea that we do not have.

## 12. Theorem 5: the local condition with weights

Sections 12 to 16 were added on 2 January 2027. Theorem 2 prices all excitations at the lowest empty level and lets them interfere in phase everywhere. Both losses can be reduced, because the square that has to be paid is that of one sum over bands and k, and a sum can be estimated with weights.

Let u_ik be the eigenfunctions of H_k on Ran P_k with levels ε_ik, w_ik = X_k u_ik, and

    δ₁ = 4Re⨍X_k(x,x) = 4Re⨍Σ_i w_ik(x)ū_ik(x) = 2ρG,      so that ρ_γ/ρ = 1 − a + 2G + b,   |G| ≤ √((1−a)b).

**Lemma 5 [paper; the polynomial identities also in exact arithmetic, tested].**

1. For s ≥ 1: h(s) ≤ (8/9)G² + b^{4/3}.
2. For s ≤ 1 and a < 1: h(s) ≤ (8/9)(a + |G|/√(1−a))². At a = 1, G = 0 and s² = b, and h(s) ≤ 1/3 ≤ (8/9)a², so the quotient is read as 0. If a ≤ ā < 1, then h(s) ≤ μ(8/9)G² + (8/9)(ā+√ā)a with μ = (1+√ā)/(1−ā).

*Proof.* Put f(y) = y^{4/3} − 1 − (4/3)(y−1), so h(s) = f(s²).

(1) f rises for y ≥ 1, so a may be dropped: y = 1+2G+b ≥ 1. Fix b and let φ(G) = (8/9)G² + b^{4/3} − f(1+2G+b). Then φ'' = (16/9)(1 − y^{−2/3}) ≥ 0, so a stationary point is the minimum. φ' = 0 means G = (3/2)(y^{1/3} − 1). With y = z³ and w = z−1 ≥ 0 this is G = (3/2)w and b = w²(w+3), and every b ≥ 0 has such a w. There (8/9)G² = 2w² and f = 2w² + (8/3)w³ + w⁴. So φ ≥ 0 if and only if (w+3)^{4/3}w^{8/3} ≥ (8/3)w³ + w⁴, that is (w+3)⁴ ≥ w(w+8/3)³. The difference is 4w³ + (98/3)w² + (2404/27)w + 81 > 0.

(2) Let q = √(1−a). From b ≥ G²/q² we get s² ≥ (q − |G|/q)² when G < 0, and s ≥ q when G ≥ 0. So 1−s ≤ (1−q) + |G|/q ≤ a + |G|/q. Since h'' ≤ 16/9 on [0,1], h(s) ≤ (8/9)(1−s)². Then (a+x)² ≤ (1+√ā)x² + (1+1/√ā)a², and a² ≤ āa. ∎

**Weights.** Let U_ik(x) > 0 be bounded and measurable and suppose that for all i and almost every k and x

    (a)  Q_k(H_k − ε_ik − U_ik)Q_k ≥ 0,        (b)  (16/9)cρ^{−2/3}⨍Σ_i |u_ik|²/U_ik ≤ F₀.                    (7)

By Cauchy–Schwarz in (i,k), δ₁² ≤ 16(⨍Σ|u|²/U)(⨍ΣU|w|²). So

    (8/9)c∫ρ^{4/3}G² = (2/9)c∫ρ^{−2/3}δ₁² ≤ F₀ · 2⨍Σ_i⟨w_ik,(H_k−ε_ik)w_ik⟩.                            (8)

With U_ik = (8/9)cλ_ikρ^{−2/3}ρ_λ, ρ_λ = 2⨍Σ|u|²/λ, (b) holds with F₀ = 1, provided that λ is measurable, ρ_λ is finite and the U_ik are bounded. It is enough that λ is bounded above and away from 0 and that ρ has a positive minimum. Positivity of λ alone is not enough: if λ is a coordinate y ∈ (0,1) of the zone, 1/λ is not integrable and ρ_λ = ∞. λ = 1 gives U = (8/9)cρ^{1/3}, the potential of Theorem 2, but measured from the level ε_ik of each band instead of from ν.

**Theorem 5 [paper].** Assume (S), ρ > 0 everywhere, M < ∞, and (8) with some F₀ < 1, for instance from (7). Let g_Q > 0, g_P ≥ 0, β ≥ 0 with Q(H−ν)Q ≥ g_Q, P(ν−H)P ≥ g_P and H − ν ≥ T − β. Let M, R, S be as in Theorem 2, L as there with g_Q in place of κ, ā = Mn and μ as in Lemma 5. Let n₀ < 1/M be such that for all 0 < n ≤ n₀

    cLn^{1/3} ≤ 1 − μF₀     and     (1 − μF₀ − cLn^{1/3})g_Q + (1 − μF₀)g_P > (8/9)cR(ā + √ā).              (9)

Such n₀ > 0 exists. Then E(γ) > E(P) for every Λ-periodic closed-shell γ ≠ P with n = ⨍Tr(P − PγP) ≤ n₀. So P is a **strict local minimiser**. Nothing is said about states further away.

*Proof.* Put E_B = 2⨍Tr(H−ν)B ≥ 2g_Qn and E_A = 2⨍Tr(ν−H)A ≥ 2g_Pn. By Lemma 5 the loss in (1) is at most μ(8/9)c∫ρ^{4/3}G² + c∫ρ_B^{4/3} + (8/9)cR(ā+√ā)·2n. In (8), Σ_i⟨w_i,(H−ε_i)w_i⟩ = Tr(H−ν)XX\* + Tr(ν−H)X\*X. Now XX\* = QγPγQ ≤ QγQ = B because γ² ≤ γ, and in the same way X\*X ≤ A. So the first term is at most μF₀(E_B + E_A). As in Theorem 2, c∫ρ_B^{4/3} ≤ cLn^{1/3}E_B. Then

    E(γ) − E(P) ≥ (1 − μF₀ − cLn^{1/3})E_B + (1 − μF₀)E_A − (8/9)cR(ā+√ā)2n > 0.

For n → 0 the left side of (9) tends to (1−F₀)(g_Q+g_P) > 0 and the right side to 0. If n = 0, γ = P. ∎

*The energy is spent once.* μF₀, cLn^{1/3} and the rest are shares of the same E_B and add up to at most 1.

*Residual version [paper].* Drop (S), and let r² = ⨍‖R_k‖²_HS below be finite. Let u_ik be the eigenfunctions of P_kH_kP_k (Ritz functions) and R_k = Q_kH_kP_k. If the left side of (9) minus the right side is ≥ τ' > 0 for all n ≤ n₀, then E(γ) ≥ E(P) − (2/τ')⨍‖R_k‖²_HS for all γ with n ≤ n₀. *Proof.* The linear part has the extra term 4Re⨍Tr R\*X ≥ −4rξ with ξ² = ⨍‖X‖²_HS ≤ n, and 2τ'n − 4rξ ≥ 2τ'ξ² − 4rξ ≥ −2r²/τ'. ∎ This is a bound on the states near P. **It is not a lower bound of the ground-state energy.**

*Larger periods [paper].* In a supercell X has blocks from k to k'. The same proof needs (a) as Q_k'(H_k' − ε_ik − U_ik)Q_k' ≥ 0 for all pairs k, k' (differing by a wave vector of the supercell), or (8) itself for the folded crystal. (8) for changes of period Λ is not enough. As in section 4, with J = L³ cells in the supercell M does not grow (M_sc ≤ M), and S and Ω in L are those of the supercell. The n in (9) is counted per supercell, so n pairs per primitive cell enter it as Jn. The radius that we can guarantee per primitive cell shrinks like 1/J.

*Collinear spin [paper].* For each spin use ρ/2 for ρ and 2^{1/3}c for c. The factors cancel in (8), and F₀ is unchanged. L changes by a constant factor. In one spin channel the holes and the particles need not be equal in number. Only their totals over both spins are, which is enough for one ν.

### The same with the Hartree term

The smallest F₀ for which (8) holds is the number "exchange alone" of section 7, because (8) is the second variation without Hartree. Weights are one way to bound it. The Hartree term can be kept as well. Let Λ be a number F₀ in (8), and let Λ_H ≥ 0 satisfy

    (2/9)c∫ρ^{−2/3}δ₁² − ½D(δ₁,δ₁) ≤ Λ_H · 2⨍Σ_i⟨w_i,(H−ε_i)w_i⟩      for all families w_ik ∈ Ran Q_k.        (10)

**Theorem 6 [paper].** Assume (S), ρ > 0, a gap (g_Q > 0), M < ∞ and Λ_H < 1. Then P is a strict local minimiser among Λ-periodic closed-shell states, in the same sense as in Theorem 5. Λ itself need not be below 1.

*Proof.* Λ < ∞: with λ = 1, (8) holds with (8/9)cR/(g_Q+g_P). Write δ = δ₁ + e, e = ρ_B − ρ_A. For 0 < θ < 1, ½D(δ,δ) ≥ ½(1−θ)D(δ₁,δ₁) − (1/(2θ))D(e,e). The quadratic loss minus the first term is at most [(1−θ)Λ_H + (μ−1+θ)Λ]·(E_B+E_A). Fix θ first, so small that (1−θ)Λ_H + θΛ < 1. Then the factor is below 1 for all small ā, that is for small n. It remains to see that D(e,e) is small against E_B + n. With S' = Σ_{G≠0}|G|^{−4}, |ê(G)| ≤ ‖e‖₁ and Parseval give D(e,e) ≤ 4π(S'/Ω)^{1/2}‖e‖₁‖e‖₂. For ρ_B, ‖ρ_B‖₁ = 2n, and ‖ρ_B‖₂ ≤ (S/Ω)^{1/2}(2+(1+2β)/g_Q)E_B was shown in Theorem 2. For ρ_A ≤ Mnρ, D(ρ_A,ρ_A) ≤ 4π(S'/Ω)^{1/2}·2n·Mn‖ρ‖₂. So D(e,e) ≤ 2D(ρ_B,ρ_B) + 2D(ρ_A,ρ_A) ≤ C n(E_B + n) with explicit C. With θ fixed, this term, cLn^{1/3}E_B and (8/9)cR(ā+√ā)2n are all small against E_B + E_A ≥ 2(g_Q+g_P)n for small n, and the difference is positive. ((9) itself with F₀ = Λ may fail.) ∎

So a gap between *all* occupied and *all* empty levels together with Λ_H < 1 is enough, and c need not be small. The gap g_Q + g_P > 0 is the indirect one, and a large direct gap cannot replace it. *Example.* Unit cube, constant mode 1 and v = √2 cos(2πlx), the other levels high. Split the zone into halves, each with a uniform coordinate y ∈ (0,1). Let the levels of (1, v) be (−y², 4) on one half and (−4, y²) on the other. All direct gaps are ≥ 4 and (S) holds at ν = 0, but g_Q + g_P = 0. Empty 1 for y < 2n on the first half and fill v for y < 2n on the second. Then X = 0, the linear cost is 16n³/3, δ = 2n cos(4πlx), and the other terms are n²[1/(4πl²) − (4/9)c2^{−2/3}] + O(n³) < 0 for l ≥ 1. A small ρ enters only through M, which makes n₀ small and not the condition stronger. (10) is a statement on density changes only, so it is the better one to certify if only one period matters. It does not help against spin changes, where the Hartree term vanishes, and at small wave vectors D only helps.

**Mass-dependent forms.** The term cLn^{1/3} is already one: the power ρ_B^{4/3} costs less when few electrons move. We did not find a mass-dependent version that turns Theorem 5 into a global statement for diamond or silicon.

## 13. Theorem 7: a global condition with the layers of the crystal

Theorem 1 pays ρ_B^{4/3} with the kinetic energy of free electrons. The crystal's own levels can be used instead.

Let ν_e, ν_h lie in the closed gap. For a point x and s > 0 let N(s,x) be the density at x of the states of Ran Q with level at most ν_e + s, and N^h(s,x) that of the states of Ran P with level at least ν_h − s, both with the factor 2. Put

    Φ_x(t) = ∫₀^∞ (√t − √N(s,x))₊² ds,      Φ^h_x(t) the same with N^h.

**Lemma 6 [paper, tested].** 2⨍Tr(H−ν_e)B ≥ ∫Φ_x(ρ_B(x))dx and 2⨍Tr(ν_h−H)A ≥ ∫Φ^h_x(ρ_A(x))dx.

*Proof.* Let P_s be the projector on the states counted in N(s,·). ⨍Tr(H−ν_e)B = ∫₀^∞⨍Tr (Q−P_s)B(Q−P_s) ds. Take the columns √2 B_k^{1/2}e_j as in Lemma 2 and split them on the left by P_s and Q − P_s. At almost every x the norm √ρ_B(x) is at most the sum of the norms of the two parts, and that of the first is at most √N(s,x), because B ≤ 1 and N has the factor 2. So the density of (Q−P_s)B(Q−P_s) is at least (√ρ_B − √N)₊². Integrate over x and s. The second claim is the same with ν_h − H on Ran P. ∎

This is Rumin's method, which Frank, Hundertmark, Jex and Nam also start from, applied to H itself instead of −Δ.

For k ≥ 8/9 let g_k(t) = sup{f(1+2G+t) − kG² : |G| ≤ √t} and h_k(a) = sup{f(1−a+2G+t) − kG² − g_k(t) : t ≥ 0, |G| ≤ √((1−a)t)}.

**Theorem 7 [paper].** Assume (S). Suppose there are k, shares e, h ∈ [0,1] and potentials U_ik = kcλ_ikρ^{−2/3}ρ_λ, with weights as in section 12, such that

    (E)  e Φ_x(t) ≥ cρ^{4/3}g_k(t/ρ) for all t ≥ 0,        (H)  h Φ^h_x(t) ≥ cρ^{4/3}h_k(t/ρ) for 0 ≤ t ≤ ρ,
    (D)  Q_k[(H_k−ε_ik) − e(H_k−ν_e) − h(ν_h−ε_ik) − U_ik]Q_k ≥ 0 for all i, k,

and e(ε₊−ν_e) + h(ν_h−ε₋) ≤ ε₊ − ε₋, where ε₋ is the top of the occupied and ε₊ the bottom of the empty levels. Then E(P) = min E among **all** Λ-periodic closed-shell states. So P is a minimum; we do not claim that it is the only one. Where ρ = 0, the right side of (E) is read as ct^{4/3} and U_ik as 0.

*Proof.* By definition of g_k, h_k the loss is at most c∫ρ^{4/3}[kG² + g_k(b) + h_k(a)]. By (E), (H) and Lemma 6 the last two terms cost at most e·2⨍Tr(H−ν_e)B + h·2⨍Tr(ν_h−H)A. What is left of the linear part of (1) is, as ⨍Tr A = ⨍Tr B, equal to 2(1−e)⨍Tr(H−ν')B + 2(1−h)⨍Tr(ν''−H)A for all ν', ν'' with (1−e)ν' − (1−h)ν'' = hν_h − eν_e. If e + h < 2, the last hypothesis lets us choose them with ν' ≤ ε₊ and ν'' ≥ ε₋. Then both terms are ≥ 0, and B, A may be replaced by XX\* ≤ B, X\*X ≤ A. This gives 2⨍Σ_i⟨w_i,[(H−ε_i) − e(H−ν_e) − h(ν_h−ε_i)]w_i⟩, which by (D) and Cauchy–Schwarz as in (8) is at least kc∫ρ^{4/3}G². If e = h = 1, no ν', ν'' exist unless ν_h = ν_e, but none are needed: what is left is 2n(ν_e − ν_h), which is ≥ 0 by the last hypothesis and so at least 2(ν_e − ν_h)⨍Tr XX\*, and (D) reads Q_k(ν_e − ν_h − U_ik)Q_k ≥ 0, so the same last step applies. ∎

*Bookkeeping.* The shares e and 1−e of Tr(H−ν)B, and h and 1−h of Tr(ν−H)A, are each used once. Using the whole of Tr(ν−H)A in (H) and again in (D) would be wrong. The simpler test Φ_x(t) ≥ ct^{4/3} uses all of Tr(H−ν)B and leaves nothing for G² or for the holes. It is not sufficient [report, section 2; its construction was read, not derived again in every step]: let the occupied level 0 be a concentrated function u of mean zero with ∫|u|^{8/3} > 10, the constant function lie at 2c2^{1/3}, and all other levels very high. The test passes, but moving all electrons to the constant function lowers the energy.

For larger periods N and Φ do not change, but (D) is needed between all pairs k, k'.

## 14. The local condition does not give the global minimum

**Example [paper; the sign in exact rational arithmetic, [`counterexample.py`](../experiments/lda_weighted/counterexample.py) (< −0.048 Ha) and, sharper, [`test_lda_attack2.py`](../tests/test_lda_attack2.py) (< −0.236 Ha)].** Take a cubic cell of side 1, one electron pair, and for P_k the constant function in the frame e^{ikx}. So ρ = 2. Choose V_k so that H_k is diagonal in the plane waves, with level 0 for G = 0, level e = (11/9)c·2^{1/3} + 0.08 Ha for the 38 waves G = 2π(6j, ±8, 0), |j| ≤ 9, and |G+k|²/2 for all others, which is above 4. Up to a constant V_k has finite rank and is bounded uniformly in k, so it is in the class of section 1. P has a gap e, and e − (8/9)c·2^{1/3} > 0. So Theorem 2 applies, and P is a strict local minimiser.

Now fill, at every k, the one function S = D(6x)√2cos(16πy), D(x) = 19^{−1/2}Σ_{|j|≤9}e^{2πijx}. Its density has sharp peaks, and exchange gains more than the promotion costs:

    E(S) − E(P) = 2e + ½D(δ,δ) − c2^{4/3}(∫|D|^{8/3}·∫(1+cos 2πy)^{4/3} − 1) < −0.236 Ha.

So a gap, aufbau and the local conditions (3) or (7) do not make P the global minimiser. This is a made-up model. It does not say that a real crystal has a lower state. The second proof of section 16 found more examples of the same kind. Without (3) or (7), gap and aufbau do not even give a local minimum: see the example in section 16.

## 15. Weighted conditions: numbers [float]

Programs, sources and raw output: [`experiments/lda_weighted`](../experiments/lda_weighted/README.md). The density is that of section 6: self-consistent, exchange only, GTH-PADE potentials. Silicon is added. Lowest levels in Ry, with Ha and eV for the main column. The last column encloses the smallest F₀ that any weight can reach in (7), rounded outwards: the upper value is reached by weights we have, and the lower one is a dual bound that no weight beats (both in floats, for the discretised crystal, k-points of the grid only). F₀ < 1 means that the condition holds there.

| crystal, cutoff, m | gap on the grid | λ = 1 | λ = direct gap | λ = √gap | F₀ < 1 | best weight found, Ry | the same, Ha / eV | F₀ between |
|---|---|---|---|---|---|---|---|---|
| fcc He, 20 Ry, 4 | 1.062 | +0.872 | +0.896 | +0.884 | **holds** | +0.866 | +0.433 / +11.79 | 0.217 and 0.236 |
| fcc He, 20 Ry, 6 | 1.060 | +0.872 | +0.896 | +0.884 | **holds** | +0.849 | +0.424 / +11.55 | 0.200 and 0.256 |
| fcc He, 30 Ry, 4 | 1.114 | +0.916 | +0.938 | +0.927 | **holds** | +0.878 | +0.439 / +11.95 | 0.190 and 0.257 |
| fcc Ar, 15 Ry, 4 | 0.620 | +0.327 | +0.431 | +0.387 | **holds** | +0.416 | +0.208 / +5.66 | 0.285 and 0.344 |
| fcc Ar, 15 Ry, 6 | 0.620 | +0.327 | +0.432 | +0.387 | **holds** | +0.401 | +0.200 / +5.46 | 0.279 and 0.369 |
| fcc Ar, 20 Ry, 4 | 0.595 | +0.303 | +0.411 | +0.365 | **holds** | +0.375 | +0.187 / +5.10 | 0.285 and 0.386 |
| diamond, 15 Ry, 4 | 0.184 | −0.291 | +0.129 | −0.022 | **holds** | +0.188 | +0.094 / +2.56 | 0.483 and 0.491 |
| diamond, 15 Ry, 6 | 0.158 | −0.290 | +0.136 | −0.016 | **holds** | +0.183 | +0.091 / +2.49 | 0.467 and 0.505 |
| diamond, 25 Ry, 4 | 0.297 | −0.271 | +0.137 | −0.013 | **holds** | +0.183 | +0.092 / +2.49 | 0.490 and 0.549 |
| silicon, 10 Ry, 4 | 0.047 | −0.240 | −0.072 | −0.093 | **holds** | +0.055 | +0.028 / +0.75 | 0.693 and 0.702 |
| silicon, 10 Ry, 6 | 0.049 | −0.239 | −0.003 | −0.084 | **holds** | +0.052 | +0.026 / +0.71 | 0.675 and 0.722 |
| silicon, 16 Ry, 4 | 0.039 | −0.242 | −0.145 | −0.097 | **holds** | +0.047 | +0.024 / +0.64 | 0.678 and 0.742 |

In every run of the table a weight was found. λ = 1 is Theorem 2 with each band measured from its own level. That alone does not help diamond enough. The direct gap of each band at each k, λ_ik = min over empty levels minus ε_ik, does, and is a simple candidate for a certificate. λ_ik = √(direct gap) fails for diamond. For silicon none of the three simple weights works, and the optimised one does. We had expected F₀ > 1 for silicon, so that expectation was wrong.

"Best weight found" is the one with the smallest F₀ that the search reached, not the one with the largest margin, which is why its margin can be below that of a simple weight (helium, argon). The largest margin over all weights was computed for three runs: between 0.984 and 1.105 Ry for helium (20 Ry), 0.344 and 0.355 Ry for diamond (15 Ry), 0.107 and 0.120 Ry for silicon (10 Ry), all at m = 4. It may exceed the indirect gap, because each band is measured from its own level.

**Radius.** n₀ of Theorem 5 with these weights, in pairs per cell, m = 4: 2.4·10⁻³ for helium (20 Ry), 1.8·10⁻⁴ for argon (15 Ry), 3.3·10⁻⁶ for diamond (15 Ry) and 2.1·10⁻⁸ for silicon (10 Ry). The helium radius in section 4 belongs to Theorem 2 at 30 Ry, so the two are not comparable. The runs for diamond and silicon used F₀ = 0.4883 and 0.6989, from an earlier search than the table; those weights were not kept.

**Plain conditions, all four crystals.** Margins of Theorems 2 and 1, the latter with the imported kinetic constant. The rows of section 6 are repeated, with silicon and the finer mesh added.

| crystal, cutoff, m | Theorem 2, Ry | Ha / eV | Theorem 1, best θ, Ry | Ha / eV |
|---|---|---|---|---|
| fcc He, 20 Ry, 4 | +0.828 | +0.414 / +11.27 | −0.134 | −0.067 / −1.82 |
| fcc He, 20 Ry, 6 | +0.827 | +0.413 / +11.25 | −0.136 | −0.068 / −1.85 |
| fcc He, 30 Ry, 4 | +0.861 | +0.430 / +11.71 | −0.161 | −0.081 / −2.19 |
| fcc Ar, 15 Ry, 4 | +0.327 | +0.164 / +4.45 | −0.380 | −0.190 / −5.17 |
| fcc Ar, 15 Ry, 6 | +0.327 | +0.164 / +4.45 | −0.383 | −0.191 / −5.21 |
| fcc Ar, 20 Ry, 4 | +0.303 | +0.151 / +4.12 | −0.407 | −0.203 / −5.54 |
| diamond, 15 Ry, 4 | −0.460 | −0.230 / −6.26 | −1.383 | −0.692 / −18.82 |
| diamond, 15 Ry, 6 | −0.459 | −0.229 / −6.24 | −1.382 | −0.691 / −18.80 |
| diamond, 25 Ry, 4 | −0.343 | −0.172 / −4.67 | −1.419 | −0.710 / −19.31 |
| silicon, 10 Ry, 4 | −0.350 | −0.175 / −4.76 | −0.940 | −0.470 / −12.79 |
| silicon, 10 Ry, 6 | −0.348 | −0.174 / −4.74 | −0.940 | −0.470 / −12.79 |
| silicon, 16 Ry, 4 | −0.360 | −0.180 / −4.90 | −0.961 | −0.480 / −13.07 |

The finer mesh changes the margins by at most 0.003 Ry. The cutoff matters more.

**Silicon's second variation**, as in section 7 but with m = 4: 0.422 for exchange alone and 0.045 with Hartree at 10 Ry, 0.412 and 0.042 at 16 Ry. On the 10 Ry grid no weight in (7) brings F₀ below 0.693, while the optimum of (8), Λ for exchange alone, is 0.422. These are different quantities; the difference is what the Cauchy–Schwarz step from (8) to (7) gives away.

**Every pair of k-points (larger periods).** Here U_ik = s_ik g(x), with one function g of full symmetry. The result is an upper bound of F₀ only, so for silicon nothing is decided. A value below 1 covers the supercells whose wave vectors lie on the 4×4×4 grid, and no others. Shifts between grid points say nothing about source points k off the grid.

| crystal, cutoff, m | F₀ at most | margin, Ry | margin, Ha / eV |
|---|---|---|---|
| fcc He, 20 Ry, 4 | 0.324 | +0.837 | +0.419 / +11.39 |
| fcc Ar, 15 Ry, 4 | 0.418 | +0.371 | +0.185 / +5.04 |
| diamond, 15 Ry, 4 | 0.787 | +0.039 | +0.020 / +0.53 |
| diamond, 25 Ry, 4 | 0.781 | +0.066 | +0.033 / +0.89 |
| silicon, 10 Ry, 4 | 1.346 | none found | |

**Global conditions with layers (Theorem 7).**

| crystal, cutoff, m | least Φ_x(t)/(ct^{4/3}) | shares e, h | left over, share of the gap | F of (D) between | result |
|---|---|---|---|---|---|
| fcc He, 20 Ry, 4 | 1.28 | 0.69, 0.44 | 0.21 | 0.849 and 0.963 | **holds** |
| fcc He, 20 Ry, 6 | 1.27 | 0.74, 0.44 | 0.23 | 0.887 and 0.954 | **holds** |
| fcc He, 30 Ry, 4 | 1.20 | 0.69, 0.47 | 0.19 | 1.003 and 1.023 | fails |
| fcc Ar, 15 Ry, 4 | 1.11 | 0.83, 0.57 | 0.05 | 2.423 and 2.734 | fails |
| fcc Ar, 15 Ry, 6 | 1.12 | 0.83, 0.57 | 0.05 | 2.465 and 2.732 | fails |
| fcc Ar, 20 Ry, 4 | 1.03 | 0.88, 0.61 | 0.04 | 3.111 and 3.596 | fails |
| diamond, 15 Ry, 4 | 0.43 | 0.98, 0.99 | −0.28 | | fails |
| silicon, 10 Ry, 4 | 0.21 | 1.35, 1.68 at best | none | | fails |

Here (E) and (H) fix the least shares e and h, and (D) is tested with what is left. The scan runs over k = 8/9, 1, 1.2, 1.6, 2 and a finite list of pairs of levels ν_e, ν_h; the row shows the best combination found. "Fails" means: at the tested parameters. For helium and argon no weight works for the pair shown, by a dual bound. For diamond and silicon (E) and (H) together need more than the gap for every pair tested. Values of k and pairs of levels between those tested are not excluded, except as said below.

- **Helium** passes at 20 Ry on both meshes, but with little room. At 30 Ry the best pair of levels just fails (F between 1.003 and 1.023). Neighbouring pairs are not excluded there: the dual bound that covers the whole scan is 0.25. F grew with the cutoff, so the pass at 20 Ry is not a converged result. It concerns the same states as Theorem 3 and does not use the imported constant K, without which Theorem 3 fails for helium (section 6).
- **Argon** passes the crude test Φ_x(t) ≥ ct^{4/3}, which is not sufficient (section 13). The layers then use up all but 5 % of the gap, and (D) fails by a factor of 2.4 or more. The other pairs of the scan looked worse with simple weights. They are not excluded one by one: the dual bound that covers the whole scan is between 0.17 and 0.64, depending on the run.
- **Diamond and silicon** fail before (D) is reached, for k = 8/9, 1, 1.2, 1.6 and 2. For silicon each of these k needs a share of at least 1.35 in (E) and 1.68 in (H), and both must be at most 1. For diamond both are below 1 from k = 1.2 on, but together they use more than the gap: the last hypothesis of Theorem 7 is missed by at least 0.28 of the gap. The shares are not monotone in k. In these runs the least share h rises from k = 8/9 to k = 1 (diamond 0.865 to 0.872, silicon 1.907 to 1.910) and then falls at the larger values tested, while e falls throughout. That h can rise is also proved for a made-up density in [`test_lda_attack2.py`](../tests/test_lda_attack2.py). A large k is excluded whatever the shares are: (D) contains the condition (7) with F₀ multiplied by 9k/8, so by the dual bounds above it fails on these grids for k > 1.84 (diamond, 15 Ry) and k > 1.29 (silicon, 10 Ry). Below that, values of k between those tested are open.
- **Larger periods.** With λ = 1, (D) between all pairs of k-points fails for helium (at best −0.13 Ry) and argon. Other weights were not tried, so for supercells we have no result from Theorem 7.
- Among the values tested, a larger k made (D) worse for helium and argon.

## 16. Projectors, and a second proof

**Nonlocal potentials.** About the potential, Theorems 1 to 7 use three facts: V_k is self-adjoint, measurable in k and bounded uniformly in k. Then H_k is self-adjoint and H − ν ≥ T − β. Each theorem has its own hypotheses besides, such as (S) or M < ∞. So separable projectors and other bounded nonlocal terms are covered, and a real local potential is not needed. The weights U_ik are multiplication operators, but they enter only through their forms on Ran Q_k.

**Gap and aufbau alone are not enough, even locally [paper; the sign in exact rational arithmetic, [`test_lda_attack2.py`](../tests/test_lda_attack2.py)].** Take the unit cube and one electron pair. At every k let the constant function have level 0, v = √2cos(2πlx) level Δ, and everything else a level above 4, all in the frame e^{ikx}. Fill cos(α)·1 + sin(α)·v. The energy changes by

    [2Δ + 8/(πl²) − (16/9)c2^{1/3}]α² + o(α²).

For l = 4 and Δ = ¼ Ha the bracket is below −0.99 Ha. So P has a gap and satisfies aufbau, and is not a local minimiser. Conditions (3) and Λ_H < 1 fail here, as they must.

**Second proof.** The unweighted claim was also proved independently, from the same question and without sight of this note. We checked each step that is used here. Both proofs agree on the identity (1), on the constants 8/9, 1/3 and 1 of Lemma 3, on the use of zone means, and on what such conditions give: a gap that is large enough against the exchange price gives a local minimum, and not a global one. They differ as follows. The table is not an order of strength.

| point | sections 2 to 9 | second proof |
|---|---|---|
| kinetic constant K per cell | 2.2350 Ha, imported (Lieb–Thirring with 1.456); since Lemma 4 also 1.2305 Ha, proved by layers | (9/70)(3π²)^{2/3} = 1.2305 Ha, proved by layers |
| potential | V_k bounded uniformly in k, projectors allowed | real and local, L^{3/2} + L^∞ |
| local condition | gap after (8/9)cρ^{1/3} on the empty states only | also ⅓cρ^{1/3} on the occupied states |
| neighbourhood | n = ⨍Tr(P−PγP), or Hilbert–Schmidt distance | mean trace norm |
| bound of ∫ρ_B^{4/3} | Hoffmann-Ostenhof and Hausdorff–Young | layers of kinetic energy |
| global condition | exact w(σ) in Theorem 1; n-dependent price in Theorem 3 | Young's inequality; n-dependent kinetic term |
| supercells, spin, correlation | treated | not treated |
| counterexamples | section 5 (finitely many n do not suffice), section 14 (local is not global), and the example above | several, to "a gap is enough" |
| residual constant | (2/τ)r² | 2r²/η, with η in the place of τ |

Nothing in one contradicts the other. Both now have the same proved kinetic constant, by the same method of Rumin (2011). Our positive result for helium with Theorem 3 still needs the imported one. The local conditions can be compared where both apply: a real local potential, bounded, with (S) and M < ∞. There ours of Theorem 2 asks for less, because for small n the price on the occupied states tends to 0. Outside this common ground neither contains the other. The second proof also found a fault in the sketch that we had both started from: the inequality for the traces was written at each k, and is true only in the zone mean. Lemma 1 has it right.

What was read of the two imported theorems is in section 3.
