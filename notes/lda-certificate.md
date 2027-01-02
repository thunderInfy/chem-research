# A certificate for a crystal with LDA exchange: local theorem and cost plan

**Result.** The sketch holds after repairs. Let P be an explicit projector with the local condition of LB Theorem 2 (1), a small residual ω (the part of HP outside the range of P, in a weighted norm) and a ball of n₀ electron pairs per cell around it. If 2ω < √n₀·b, with b the margin left at n₀, then [paper]:

1. the energy has a minimiser in the ball. It is a local minimiser among all Λ-periodic closed-shell states, lies within n₁ = 4ω²/b² pairs of P, and its energy is between E(P) − 2ω²/b and E(P) (Theorem 1);
2. under one more inequality (4), it is a projector with a gap and solves the Kohn–Sham equations with its lowest levels filled (Theorem 2);
3. under further inequalities it is the only minimiser in the ball (Theorem 3). Other self-consistent states in the ball are not excluded.

All of this is local. It says nothing about the ground-state energy, and it gets harder for larger periods.

**Decision.** Go for fcc helium: the residual must be below about 5e-6 Ry² for 1 and 2 and 3e-7 Ry² for 3, and in floats the waves outside a radius of 32 leave 7e-8 Ry² (at one k; the fit in k comes on top). The program reuses most of the helium and gap checkers and should cost under 1.5 CPU hours [estimate]. Argon is not first: it needs 3e-8 Ry², and the near-cusp of ρ^{1/3} at the nucleus is of that size. Diamond needs the weighted version of the theorems, which is not written here.

Labels: [paper] proved here on paper, read by nobody else yet; [tested] also checked on random finite examples; [float] computed without error bounds; [estimate] scaled or guessed; [conjecture]. Theorem numbers "LB" refer to [`lda-lower-bound.md`](lda-lower-bound.md). Nothing in this note is certified.

## 1. Setting

The model is the one of LB section 1, in Hartree: Λ-periodic closed-shell states γ = (γ_k), 0 ≤ γ_k ≤ 1, ⨍Tr γ_k = N, finite kinetic energy, density ρ_γ = 2⨍γ_k(x,x), cell volume Ω, and

    E(γ) = 2⨍Tr[(T_k + V_k)γ_k] + ½D(ρ_γ,ρ_γ) − c∫ρ_γ^{4/3},     c = (3/4)(3/π)^{1/3},     T_k = ½|G+k|².

V_k is self-adjoint, measurable in k, and sup_k‖V_k‖ < ∞.

**(H1) The projector.** P = (P_k) is a measurable family of projectors, each of rank N, with ranges in the waves |G| ≤ G_max. Q = 1−P, ρ = ρ_P, and ρ(x) > 0 everywhere. So ρ is continuous, ρ_min = min ρ > 0, R = max ρ^{1/3}, and M = sup_{k,x} 2P_k(x,x)/ρ(x) is finite. P need not be self-consistent.

**(H2) The operator.** H = T + V + V_H[ρ] − (4/3)cρ^{1/3} and J = H − ν − (8/9)cρ^{1/3}. There are ν, κ > 0, κ_P ≥ 0, β ≥ 0 with, at every k,

    K := QJQ ≥ κ on Ran Q,     P(ν−H)P ≥ κ_P on Ran P,     J ≥ T − β.                         (1)

**The residual.** Z_k = Q_kH_kP_k and ω² = κ⨍‖K_k^{−1/2}Z_k‖²_HS. So ω² ≤ r² := ⨍‖Z_k‖²_HS, which is finite by (H1).

**(H3) The trap.** Put S_α = Σ_G(α²+|G|²)^{−2}, L = 2^{2/3}(S₁/Ω)^{1/3}(2κ)^{−1/3}(2+(1+2β)/κ)^{2/3}. There is n₀ > 0 with, for η = √(Mn₀),

    cLn₀^{1/3} ≤ 1,   b := κ(1−cLn₀^{1/3}) + min{0, κ_P − (8/9)cR(2η+η²)} > 0,   2ω < √n₀·b.     (2)

For a state γ let A = P−PγP, B = QγQ, X = QγP, δ = ρ_γ−ρ, n(γ) = ⨍Tr A = ⨍Tr B. The ball is 𝔅 = {γ : n(γ) ≤ n₀}, and n₁ := 4ω²/b², which is < n₀ by (2).

## 2. Theorem 1: a minimiser exists, and its energy

**Theorem 1 [paper].** Assume (H1)–(H3). Then E has a minimiser γ\* over 𝔅, and every minimiser over 𝔅 satisfies

1. E(P) − 2ω²/b ≤ E(γ\*) ≤ E(P);
2. n(γ\*) ≤ n₁, hence ⨍‖γ\*_k−P_k‖²_HS ≤ 2n₁, and D(ρ\*−ρ, ρ\*−ρ) ≤ n₁b for ρ\* = ρ_{γ\*};
3. γ\* is a local minimiser among all states: E(γ) ≥ E(γ\*) if (⨍‖γ_k−γ\*_k‖²_HS)^{1/2} < (n₀−n₁)/√N;
4. ⨍Tr H\*(γ−γ\*) ≥ 0 for every state γ, where H\* is the operator of ρ\*.

*Proof. The inequality.* The sum in the proof of LB Theorem 2, with the off-diagonal term of LB Theorem 4 and the Hartree term kept, reads for n = n(γ) ≤ n₀

    E(γ)−E(P) ≥ ½D(δ,δ) + 2e(1−cLn^{1/3}) + 2n[κ_P−(8/9)cR(2√(Mn)+Mn)] + 4Re⨍Tr Z\*X,     e := ⨍Tr KB.

That sum uses (1), not self-consistency. Let z = √(e/κ), so n ≤ z². From XX\* ≤ B, ⨍‖K^{1/2}X‖²_HS ≤ e, so |⨍Tr Z\*X| ≤ (ω/√κ)√e = ωz. Hence

    E(γ) − E(P) ≥ ½D(δ,δ) + 2bz² − 4ωz     for every γ ∈ 𝔅.                                  (3) [tested]

The right side is ≥ −2ω²/b. If E(γ) ≤ E(P), then z ≤ 2ω/b, so n ≤ z² ≤ n₁, and D(δ,δ) ≤ 4ω²/b = n₁b. Also ⨍‖γ−P‖² ≤ 2n (LB Theorem 2). This gives 1 and 2 once a minimiser exists.

*Existence.* If no state of 𝔅 has E < E(P), P is a minimiser. Otherwise take a minimising sequence γ_j with E(γ_j) < E(P). By (1), ⨍Tr TB_j ≤ e+βn ≤ (κ+β)z² ≤ (κ+β)n₁, and γ ≤ 2PγP+2QγQ, so the kinetic energies are bounded. The states lie in the unit ball of L^∞(zone; bounded operators), the dual of the separable space L¹(zone; trace class). So a subsequence converges weakly-\* to some γ\*, with 0 ≤ γ\* ≤ 1. Let Π be the projector on |G| ≤ G′. The kinetic bound makes ⨍Tr(1−Π)γ_j small uniformly in j as G′ → ∞, and ⨍Tr Πγ_j converges. So ⨍Tr γ\* = N: no charge is lost. In the same way n(γ_j) = N−⨍Tr Pγ_j → n(γ\*), so γ\* ∈ 𝔅, and every Fourier coefficient of ρ_{γ_j} converges to that of ρ\*. As √ρ_{γ_j} is bounded in H¹(cell), ρ_{γ_j} → ρ\* in L^q for q < 3 along a subsequence. So the Hartree and exchange terms converge. The term of ΠVΠ converges, and the rest of V contributes at most 4 sup‖V_k‖(⨍Tr(1−Π)γ_j)^{1/2}N^{1/2}. The kinetic term is lower semicontinuous. So E(γ\*) ≤ lim E(γ_j).

*3.* |n(γ)−n(γ\*)| = |⨍Tr P(γ−γ\*)| ≤ √N(⨍‖γ−γ\*‖²)^{1/2} < n₀−n₁, so γ ∈ 𝔅.

*4.* γ_t = γ\*+t(γ−γ\*) is a state, and it lies in 𝔅 for small t > 0 because n(γ\*) < n₀. So 0 ≤ (E(γ_t)−E(γ\*))/t. Let t → 0. The exchange quotient converges by dominated convergence, since it is monotone in t and lies between integrable functions. The limit is 2⨍Tr H\*(γ−γ\*). ∎

The sketch had the error 4r²/τ′. The constant 2 is enough, and r may be replaced by the weighted ω. Near-optimality of (3) was seen in the random test: up to 88% of the allowed drop 2ω²/b was reached.

## 3. Theorem 2: the minimiser is a gapped Kohn–Sham state

4 alone says that γ\* fills the levels of H\* from below, with one Fermi level. Without a gap, that level could be partly filled. Put a = Mn₁, g = min_{G≠0}|G|, and

    v = (4πn₁b)^{1/2}/g,    f = ρ_min^{−1/6}(2n₁)^{1/2} + aΩ^{1/6}(2N)^{1/3},    w = (S_α/Ω)^{1/2}[v+(4/3)cf],
    w_P = (M/2)[R^{3/2}(2N)^{1/2}v + (4/3)cR(2√(Nn₁)+2Na)].

**Theorem 2 [paper].** Assume also that for some α > 0, w ≤ ½ and

    g\* := (1−2w)κ − w(α²+2β) + κ_P − w_P > 0.                                              (4)

Then every minimiser γ\* of Theorem 1 is a family of projectors P\*. At every k, P\*_k projects on the N lowest levels of H\*_k. One number ν\*, the same for all k, separates levels N and N+1, and their distance (also between different k) is at least g\*. So P\* solves the Kohn–Sham equations with its lowest levels filled.

*Proof.* Let W = H\*−H = V_H[ρ\*−ρ] − (4/3)c(ρ\*^{1/3}−ρ^{1/3}).

*Size of W.* A_k ≤ (Tr A_k)P_k gives ρ_A ≤ aρ, and LB Lemma 2 gives |√ρ\*−√ρ| ≤ √ρ_B + a√ρ [tested]. For s, t ≥ 0, |s^{2/3}−t^{2/3}| ≤ |s−t|t^{−1/3}, so |ρ\*^{1/3}−ρ^{1/3}| ≤ ρ^{−1/6}(√ρ_B+a√ρ). Its L² norm is at most f, by ∫ρ_B ≤ 2n₁ and Hölder on ∫ρ^{2/3}. The Hartree part has ‖V_H‖₂² ≤ (4π/g²)D ≤ v².

*On Ran Q.* For normalised ψ and u = |ψ|, ‖u‖₄² ≤ (S_α/Ω)^{1/2}(α²+‖∇u‖²), and ‖∇u‖² ≤ 2⟨T_k⟩. So |⟨W⟩| ≤ w(α²+2⟨T⟩) ≤ w(α²+2⟨J⟩+2β), and ⟨H\*−ν⟩ ≥ ⟨J⟩−|⟨W⟩| ≥ (1−2w)κ−w(α²+2β) =: m_Q.

*On Ran P.* |ψ|² ≤ P_k(x,x) ≤ ½Mρ. With ‖ρ‖₂ ≤ R^{3/2}(2N)^{1/2} and ∫ρ|ρ\*^{1/3}−ρ^{1/3}| ≤ R∫√ρ(√ρ_B+a√ρ), |⟨W⟩| ≤ w_P. So ⟨H\*−ν⟩ ≤ −(κ_P−w_P) =: −m_P.

Ran P_k has dimension N and Ran Q_k codimension N. By min–max, level N of H\*_k is ≤ ν−m_P and level N+1 is ≥ ν+m_Q, for all k. By (4) some ν\* lies between, and the distance is ≥ g\*. The family P\* = 1(H\* < ν\*) is a state. By 4, ⨍Tr(H\*−ν\*)(P\*−γ\*) ≥ 0. But (H\*−ν\*)(P\*−γ\*) has nonpositive trace at every k, and zero only if γ\*_k = P\*_k. ∎

## 4. Theorem 3: one minimiser in the ball

Let ζ = sup_k‖Z_k‖, let j ≥ 0 bound the spectrum of −PJP from above, and put

    θ = (2/g\*)[ζ + (M/2)^{1/2}(R^{3/2}v + (4/3)cR(√(2n₁)+a√(2N)))],     w′ = (S_α/Ω)^{1/2}(v+3cf),     y = w′(α²+2β),
    κ₂ = (1−2w′)[κ(1−θ²/4) − θ(ζ+(8/9)cR) − θ²j/4] − y − (8/9)cRθ,     β₂ = β+y+(8/9)cRθ,
    κ₃ = κ_P − w_P − (8/9)cR(θ+θ²) − (y+2w′w_P)/(1−2w′),
    L₂ = 2^{2/3}(S₁/Ω)^{1/3}(2κ₂)^{−1/3}[(2+(1+2β₂)/κ₂)/(1−2w′)]^{2/3}.

**Theorem 3 [paper].** Assume also θ ≤ ¼, w′ < ½, κ₂ > 0, cL₂(4n₁)^{1/3} ≤ 1 and κ₂(1−cL₂(4n₁)^{1/3}) + κ₃ > 0. Then the minimiser of E over 𝔅 is unique.

*Proof.* Let P\*, P′ be two minimisers, both as in Theorem 2, and Q\* = 1−P\*. From H\*Q\*P − Q\*P(PH\*P) = Q\*QH\*P and the separation g\* of the two spectra, ‖Q\*_kP_k‖ ≤ ‖QH\*P‖/g\* ≤ (ζ+‖WP‖)/g\* ≤ θ/2. The ranks agree, so ‖P\*−P‖ ≤ θ/2, and the same for P′. So ‖P′−P\*‖ ≤ θ. Compare P′ with P\*, and let A, B, n, ρ_A, ρ_B now refer to P\*. Then A = P\*(1−P′)P\* ≤ θ²P\*, so ρ_A ≤ θ²ρ\*, and n = ½⨍‖P′−P\*‖² ≤ 4n₁ by 2 of Theorem 1. The two cases in the proof of LB Theorem 2, with θ for its η, bound the loss by (8/9)cρ\*^{1/3}[(1+θ)ρ_B+(θ+θ²)ρ_A] + cρ_B^{4/3}. The off-diagonal term is zero, because P\* commutes with H\*. It remains to bound two forms. Write ρ\*^{1/3} ≤ ρ^{1/3}+|ρ\*^{1/3}−ρ^{1/3}| and note 4/3+(8/9)(1+θ) ≤ 3.

*On Ran Q\*.* A unit ψ there has ‖Pψ‖ ≤ θ/2, and QJP = Z−(8/9)cQρ^{1/3}P. So ⟨J⟩ ≥ κ(1−θ²/4)−θ(ζ+(8/9)cR)−θ²j/4. Then J₂ := H\*−ν−(8/9)c(1+θ)ρ\*^{1/3} ≥ J−w′(α²+2T)−(8/9)cRθ ≥ (1−2w′)J−y−(8/9)cRθ as forms. This gives J₂ ≥ κ₂ on Ran Q\*, and T ≤ (J₂+β₂)/(1−2w′).

*On Ran P\*.* There ⟨ν−H\*⟩ ≥ κ_P−w_P by min–max. Let x = w′(α²+2⟨T⟩). From ⟨T⟩ ≤ ⟨J⟩+β ≤ w_P+x+β, x ≤ (y+2w′w_P)/(1−2w′). So ⟨ν−H\*−(8/9)c(θ+θ²)ρ\*^{1/3}⟩ ≥ κ₃.

As in LB Theorem 2, with L₂ for L, E(P′)−E(P\*) ≥ 2n[κ₂(1−cL₂(4n₁)^{1/3})+κ₃] > 0 unless n = 0, that is P′ = P\*. But the energies are equal. ∎

**What the theorems do not say.**

- *Nothing about the ground state.* Another state far from P may have lower energy. The interval is for the minimum over 𝔅 only.
- *Other self-consistent states in 𝔅* that are not minimisers over 𝔅 are not excluded.
- *Closed shells only.* Spin-polarised states are not competitors. LB section 9 would be the place to start.
- *Larger periods.* For a supercell of 𝓛 cells both n and ω² are counted per supercell. n₀ stays about the same and ω² grows like 𝓛, so (2) fails for large 𝓛 at a fixed residual. For each fixed 𝓛 a small enough ω repairs it. A statement uniform in 𝓛 is open.
- The model is a fixed pseudopotential with exchange only.

## 5. From a finite check to (1)

**Lemma 1 [paper].** Let P_k have rank N, PJP ≤ −h on Ran P, and let level N+1 of J_k be ≥ t > −h. Then QJQ ≥ t − ‖QJP‖²/(t+h) on Ran Q.

*Proof.* J−t is negative definite on Ran P. For φ ∈ Ran Q put φ′ = φ−(PJP−t)^{−1}PJφ. It is orthogonal to Ran P in the form of J−t, so ⟨φ′,(J−t)φ′⟩ ≥ 0; otherwise J would have N+1 levels below t. The left side is ⟨φ,(J−t)φ⟩+⟨PJφ,(t−PJP)^{−1}PJφ⟩. ∎

This matters because the mesh check of the gap route (Lemma 7 of [`gap-route-general.md`](gap-route-general.md)) bounds level N+1, not QJQ. The cost is small [float, 2×2×2 mesh, `range.py`]: for helium at 40 Ry the margin κ+κ_P is 0.878 Ry and the lemma keeps 0.856 Ry. For argon at 25 Ry it is 0.283 and 0.253 Ry.

**The residual.** Since J ≥ κ on Ran Q and J ≥ T−β, K ≥ QD_sQ with D_s = (1−s)κ+s(T−β), for 0 ≤ s < κ/(κ+β). D_s > 0 is diagonal, and (QD_sQ)^{−1} ≤ QD_s^{−1}Q. So ω² ≤ κ⨍Tr Z\*D_s^{−1}Z. Replacing |G+k| by its minimum over k for each G keeps the integrand a polynomial in k, so the exact quadrature still applies.

**The exact projector.** The gap route has a polynomial frame U(k) with S = U\*U = 1+F, and P = US^{−1}U\*. Let ρ̃ be the density of U(1−F)U\*, a trigonometric polynomial with exact coefficients. Since S^{−1}−(1−F) = F²S^{−1} ≥ 0, we have 0 ≤ ρ−ρ̃ ≤ ε²ρ with ε = sup‖F‖, and ∫(ρ−ρ̃) = 2⨍‖F‖²_HS. So passing from ρ̃ to ρ costs terms of second order in F.

**Non-polynomial terms.** Let p be a trigonometric polynomial near ρ^{1/3} with p ≥ p_min > 0, and d = p³−ρ, whose coefficients are known exactly. Then

    |p−ρ^{1/3}| ≤ |d|/p²,     0 ≤ ρ^{4/3} − [p⁴+(4/3)p(ρ−p³)] ≤ d²/(3p²).

(First: a³−b³ = (a−b)(a²+ab+b²). Second: the quotient of (τ^{4/3}−1−(4/3)(τ−1)) by (τ−1)² falls in τ and is 1/3 at τ = 0.) So p enters the operator in place of ρ^{1/3}. The error enters r by at most (4/3)c(½∫ρd²/p⁴)^{1/2}, enters (1) by (20/9)c·max|d|/p_min², and enters E(P) by c∫d²/(3p²). Only the first has to be sharp. The constants M, R, ρ_min, n₀ may be crude. ρ^{−2/3} is not needed for Theorems 1 to 3. It enters only with the weights of LB Theorem 5, where 1/p² can serve.

## 6. Numbers and the choice of crystal [float]

`residual.py`, `tail.py`, `fields.py` and `conditions.py` in [`experiments/lda_certificate/`](../experiments/lda_certificate/README.md); 2×2×2 mesh, pseudopotentials as in LB. Energies in Ry, r² and ω² in Ry². Two inputs of Theorem 3 are guesses: ζ = 10ω and j = 1 Ha.

| | fcc helium (80 Ry) | argon (60 Ry) |
|---|---|---|
| margin κ+κ_P | 0.886 | 0.272 |
| M; ρ_min | 6.2; 3.0e-4 | 2.0; 1.3e-4 |
| best n₀ | 2.1e-4 | 1.1e-5 |
| largest ω² for Theorem 1 / 2 / 3 | 6.3e-6 / 5.0e-6 / 3.2e-7 | 3.2e-8 / 3.2e-8 / 2.5e-9 |
| r² from waves outside G_max | 28: 3.0e-6; 30: 4.9e-7; 32: 6.8e-8 | 19: 1.3e-7; 21: 5.0e-8; 24: 5.4e-8 |
| r² from cutting ρ^{1/3} at q | 20: 4.0e-12; 24: 5.5e-13; 30: 5.9e-16 | 30: 3.6e-8; 42: 6.4e-9; 48: 3.4e-9 |
| at ω² = 1e-7 / 1e-8 | n₁ 5.9e-7, width 2.4e-7, g\* 0.81 | n₁ 1.0e-6, width 1.0e-7, g\* 0.19 |

**Helium.** Theorem 2 of LB (no weights) is enough. G_max = 32 (about 56 000 waves) meets all three theorems with a factor of about 4 in ω² even without the weights D_s. This counts only the waves outside G_max, at one k; the fit of the frame in k comes on top. Today's helium check already uses 37. ρ^{1/3} is harmless.

**Argon.** The unweighted margin is enough for (1). The residual is not: r² stops falling near 5e-8, because ρ has its minimum at the nucleus and ρ^{1/3} has a near-cusp there. The weights D_s damp the waves outside G_max, so argon may still pass Theorem 1, but the cut of ρ^{1/3} leaves no room at q = 30 and little at 42. A fixed smooth core density ρ_c ≥ 0 inside the exchange, −c(ρ+ρ_c)^{4/3}, would remove the cusp. It is a different model. All loss bounds stay valid, because the Taylor integrand (4/9)c(ρ+tδ+ρ_c)^{−2/3}δ² only gets smaller [paper].

**Diamond.** The unweighted margin is negative (−0.34 Ry), so (1) fails. Theorems 1 to 3 would have to be redone from LB Theorem 5, with a polynomial majorant of its weights at every k. The bound F₀ ≤ 0.55 leaves room, but n₀ ≈ 3.3e-6 asks for a residual of a few 1e-9 Ry² [estimate]. That is about the planned fine run without exchange (3.5e-9), so there is no room today.

If n₀ is too small in some crystal, there are two levers. One is a smaller ω. The other is L: at the best n₀ we have cLn₀^{1/3} ≈ 0.63 for both crystals, so L sets n₀, and n₀ grows like L^{−3}. Our L uses the crude β = max of −(J−T), about 16 Ha, so a better lower bound of J by the kinetic energy should help most [conjecture].

## 7. Plan for the program (fcc helium)

Every item is a finite list of rational or interval inequalities. Slack is from the floats above.

| quantity | needed accuracy | method | cost | status |
|---|---|---|---|---|
| frame U, ρ̃, S, F; ε | ε ≤ 1e-3 | exact integers, Gauss quadrature in k | in the energy half | reused |
| p, d = p³−ρ̃, p_min > 0 | r² part ≤ 1e-9 Ry²; p_min/p_max ≈ 0.056 | cubes of polynomials by exact convolution; grid plus derivative bound | minutes, < 1 GB [estimate] | **new** |
| r² or ω², infinite tail included | ≤ 1e-7 Ry² (limit 3.2e-7) | `energy.py` of helium with potential V+V_H−(4/3)cp; finite, as all factors are polynomials | 295 s, 0.85 GB measured without exchange; guess 2–4 times that | reused, new potential |
| level N+1 of J, every k, infinite basis | slack 0.8 Ry | `gap.py`, Lemma 7, potential V+V_H−(20/9)cp | about 2 min (argon, measured) | reused, new potential |
| top of PHP (κ_P), h, ‖QJP‖, ζ, j, every k | 0.05 Ry; ζ ≤ 10ω | N×N matrices, polynomial in k: mesh plus derivative bound | minutes [estimate] | **new**, small |
| Lemma 1, split κ, κ_P, ν; β | crude; β from max of −(J−T) | arithmetic | seconds | **new** |
| M, R, ρ_min | a factor 2 (M varied 4.0–7.4 between runs) | grid in (k,x) plus derivative bound, near vacuum relative to ρ | 10–30 min [estimate] | **new** |
| S_α/Ω, L, n₀, n₁, b | 1% | partial sum plus integral tail | seconds | **new** |
| E(P), both sides | 1e-8 Ry | existing terms plus c∫[p⁴+(4/3)p(ρ̃−p³)], remainder, ρ−ρ̃ | in the energy half | part new |
| join: (2), (4), Theorem 3 | — | interval arithmetic | seconds | **new** |

Total: under 1.5 CPU hours and about 3 GB [estimate], on one of the 4 cores. The smallest new piece is the pair (p, d, p_min). It can be built and tested alone.

**Decision: go for fcc helium.** Aim at ω² ≤ 1e-7 Ry². The interval would then have width about 2.4e-7 Ry plus the enclosure of E(P), and Theorem 3 would apply. **No-go for argon as first target**, and for diamond until the weighted version is written.

Stop rules: (a) a proved M above about 30, where the term with η = √(Mn₀) uses up κ_P [estimate]; (b) p_min not provable at q = 30; (c) ω² above 3e-6 after the exchange term is included. In each case report the value and stop.

## 8. What was known

Searched on 2 January 2027; we give the statements as we read them. Conditional theorems exist. *We did not find* a crystal for which one is closed in the periodic continuum Kohn–Sham LDA model, nor a guaranteed energy interval for one. That is a statement about our search.

- Wang and Yang (2026), [arXiv 2612.27284](https://arxiv.org/abs/2612.27284), Theorem P and C40: a conditional statement for the continuum. If 4β²qη ≤ 1 in their constants and the gap survives, a solution lies in an explicit ball. For silicon with provable constants the condition is missed by a factor 50 to 180 (C46). This is the closest result. We read their summary of the claims, not the proofs.
- Gontier, Lewin and Nazar (2021), [arXiv 2002.04963](https://arxiv.org/abs/2002.04963), Theorem 26 and Lemma 30: for a small exchange constant, a gapped global minimiser. The threshold is not computed.
- Dusson and Maday (2023), [arXiv 2303.01273](https://arxiv.org/abs/2303.01273), section 3, quoting a Newton–Kantorovich theorem: with γ the norm of the inverse derivative, ε the preconditioned residual and L the Lipschitz bound on the ball, 2γL(2ε) ≤ 1 gives a unique zero within 2ε. They make it computable for Gross–Pitaevskii equations. They give no such statement for Kohn–Sham.
- Cancès, Chakir and Maday (2012), [arXiv 1003.1612](https://arxiv.org/abs/1003.1612), Theorem 4.1, and Chen et al. (2013), [arXiv 1108.1891](https://arxiv.org/abs/1108.1891), Theorem 3.1: a priori convergence of discrete Kohn–Sham LDA solutions near a minimiser whose second variation is assumed coercive.
- Bordignon et al. (2025), [arXiv 2409.11769](https://arxiv.org/abs/2409.11769): guaranteed energy bounds for convex functionals. LDA exchange is not convex.
- Cancès, Dusson, Kemlin and Levitt (2022), [arXiv 2111.01470](https://arxiv.org/abs/2111.01470): practical error bounds by linearisation, not guaranteed.
- Anantharaman and Cancès (2009), Ann. IHP (C) 26, 2425: existence of minimisers for LDA and GGA-type models.

The compactness argument and the argument from the first variation to a projector are standard; see also [`minimiser-from-interval.md`](minimiser-from-interval.md).
