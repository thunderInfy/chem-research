# A certificate for a crystal with LDA exchange: local theorem and cost plan

**Result.** Let P be an explicit projector with the local condition of LB Theorem 2 (1), a small residual ω (the part of HP outside the range of P, in a weighted norm) and a ball of n₀ electron pairs per cell around it. If 2ω < √n₀·b, with b the margin left at n₀, then [paper]:

1. the energy has a minimiser in the ball. It is a local minimiser among all Λ-periodic closed-shell states, lies within n₁ = 4ω²/b² pairs of P, and its energy is between E(P) − 2ω²/b and E(P) (Theorem 1);
2. under one more inequality (4), it is a projector with a gap and solves the Kohn–Sham equations with its lowest levels filled (Theorem 2);
3. under further inequalities the ball has one minimiser (Theorem 3). Another state in the ball that fills the levels of its own operator from below must have energy above E(P);
4. then the solution is also the strict minimiser in every supercell, among states with at most n_s excited pairs per supercell, n_s independent of the supercell (Theorem 4). A radius per primitive cell does not follow: an artificial potential gives a counterexample (section 4).

All of this is local. It says nothing about the ground-state energy. ω can be bounded without inverting the Gram matrix of the orbitals (Lemma 2).

**Done for one trial frame of fcc helium, with exchange only.** Programs prove the hypotheses of Theorems 1 to 3 for it ([the join](../experiments/lda_certificate/README.md#the-join-theorems-1-to-3-for-this-frame-joinpy)). In the ball n₀ = 1.4e-6 around this P there is exactly one minimiser γ\*. Its energy, without the ion-ion energy and the finite G = 0 constant of the pseudopotential, is in [−2.966485129848, −2.966485046052] Ry per primitive cell, and its gap is at least 0.675 Ry. This is local: a state outside the ball may have a lower energy, and nothing is said about the ground state.

**The decision before that run.** Go for fcc helium: the residual must be below about 5e-6 Ry² for 1 and 2 and 3e-7 Ry² for 3, and in floats the waves outside a radius of 32 leave 7e-8 Ry² (at one k; the fit in k comes on top). The program reuses most of the helium and gap checkers; we expected under 1.5 CPU hours, and the three long runs took about 20 CPU minutes. Argon comes later: it needs 3e-8 Ry², and the near-cusp of ρ^{1/3} at the nucleus is of that size. Diamond needs the weighted version of the theorems, which is not written here.

Labels: [paper] proved here on paper; [tested] also checked on random finite examples; [float] computed without error bounds; [estimate] scaled or guessed; [conjecture]. Theorems 1 to 3 and Lemma 1 went through one blind attack ([`attack.md`](../experiments/lda_certificate/attack.md)) and were repaired after it. Lemma 2, Theorem 4, the supercell example and the density bounds went through a second one ([`attack-2.md`](../experiments/lda_certificate/attack-2.md)). It found no fault in Theorem 4 and the example. Lemma 2 and the density bounds were repaired after it. A third one ([`attack-cuberoot.md`](../experiments/lda_certificate/attack-cuberoot.md)), by a blind reader of another model family, derived (6), (7) and the bounds of `cuberoot.py` again. It found no fault in the mathematics; the output and the input checks of the program were repaired after it. "LB" refers to [`lda-lower-bound.md`](lda-lower-bound.md). The note itself has only paper proofs and floats. The proved numbers for the trial frame come from programs; they, their assumptions and the place of every hypothesis are in [the README](../experiments/lda_certificate/README.md#the-join-theorems-1-to-3-for-this-frame-joinpy). `ratio.py` and `join.py` were read by us only.

## 1. Setting

The model is the one of LB section 1, in Hartree: Λ-periodic closed-shell states γ = (γ_k), 0 ≤ γ_k ≤ 1, ⨍Tr γ_k = N, finite kinetic energy, density ρ_γ = 2⨍γ_k(x,x), cell volume Ω, and

    E(γ) = 2⨍Tr[(T_k + V_k)γ_k] + ½D(ρ_γ,ρ_γ) − c∫ρ_γ^{4/3},     c = (3/4)(3/π)^{1/3},     T_k = ½|G+k|².

V_k is self-adjoint, measurable in k, and sup_k‖V_k‖ < ∞. A state is a family up to changes on a set of k of measure zero. Equality and uniqueness of states are meant in this sense; statements "at every k" about a state γ\* of Theorem 2 are about its spectral representative P\*_k = 1(H\*_k < ν\*).

**(H1) The projector.** P = (P_k) is a measurable family of projectors, each of rank N, with ranges in the waves |G| ≤ G_max. Q = 1−P, ρ = ρ_P, and ρ(x) > 0 everywhere. So ρ is continuous, ρ_min = min ρ > 0, R = max ρ^{1/3}, and M = sup_{k,x} 2P_k(x,x)/ρ(x) is finite. P need not be self-consistent.

**(H2) The operator.** H = T + V + V_H[ρ] − (4/3)cρ^{1/3} and J = H − ν − (8/9)cρ^{1/3}. There are a real ν and numbers κ > 0, κ_P ≥ 0, β ≥ 0 with, at every k,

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

The sketch had the error 4r²/τ′. The constant 2 is enough, and r may be replaced by the weighted ω. The constant cannot be lowered in general: section 3 of the attack report, [`attack.md`](../experiments/lda_certificate/attack.md), has a family of examples in which the drop tends to 2ω²/b. Our random test (`trial.py`) reached 88% of it, the one in the report 99.985% [tested].

## 3. Theorem 2: the minimiser is a gapped Kohn–Sham state

4 alone says that γ\* fills the levels of H\* from below, with one Fermi level. Without a gap, that level could be partly filled. Put a = Mn₁, g = min_{G≠0}|G|, and

    v = (4πn₁b)^{1/2}/g,    f = ρ_min^{−1/6}(2n₁)^{1/2} + aΩ^{1/6}(2N)^{1/3},    w = (S_α/Ω)^{1/2}[v+(4/3)cf],
    w_P = (M/2)[R^{3/2}(2N)^{1/2}v + (4/3)cR(2√(Nn₁)+2Na)].

**Theorem 2 [paper].** Assume also that for some α > 0, w ≤ ½ and

    g\* := (1−2w)κ − w(α²+2β) + κ_P − w_P > 0.                                              (4)

Then every minimiser γ\* of Theorem 1 is, as a state, a family of projectors P\*. At every k, P\*_k projects on the N lowest levels of H\*_k. One number ν\*, the same for all k, separates levels N and N+1, and their distance (also between different k) is at least g\*. So P\* solves the Kohn–Sham equations with its lowest levels filled.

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

**Theorem 3 [paper].** Assume the hypotheses of Theorem 1, those of Theorem 2 with (4) and the same α, and θ ≤ ¼, w′ < ½, κ₂ > 0, cL₂(4n₁)^{1/3} ≤ 1 and κ₂(1−cL₂(4n₁)^{1/3}) + κ₃ > 0. Then E has one minimiser over 𝔅, as a state.

*Proof.* Let P\*, P′ be two minimisers, both as in Theorem 2, and Q\* = 1−P\*. From H\*Q\*P − Q\*P(PH\*P) = Q\*QH\*P and the separation g\* of the two spectra, ‖Q\*_kP_k‖ ≤ ‖QH\*P‖/g\* ≤ (ζ+‖WP‖)/g\* ≤ θ/2. The ranks agree, so ‖P\*−P‖ ≤ θ/2, and the same for P′. So ‖P′−P\*‖ ≤ θ. Compare P′ with P\*, and let A, B, n, ρ_A, ρ_B now refer to P\*. Then A = P\*(1−P′)P\* ≤ θ²P\*, so ρ_A ≤ θ²ρ\*, and n = ½⨍‖P′−P\*‖² ≤ 4n₁ by 2 of Theorem 1. The two cases in the proof of LB Theorem 2, with θ for its η, bound the loss by (8/9)cρ\*^{1/3}[(1+θ)ρ_B+(θ+θ²)ρ_A] + cρ_B^{4/3}. The off-diagonal term is zero, because P\* commutes with H\*. It remains to bound two forms. Write ρ\*^{1/3} ≤ ρ^{1/3}+|ρ\*^{1/3}−ρ^{1/3}| and note 4/3+(8/9)(1+θ) ≤ 3.

*On Ran Q\*.* A unit ψ there has ‖Pψ‖ ≤ θ/2, and QJP = Z−(8/9)cQρ^{1/3}P. So ⟨J⟩ ≥ κ(1−θ²/4)−θ(ζ+(8/9)cR)−θ²j/4. Then J₂ := H\*−ν−(8/9)c(1+θ)ρ\*^{1/3} ≥ J−w′(α²+2T)−(8/9)cRθ ≥ (1−2w′)J−y−(8/9)cRθ as forms. This gives J₂ ≥ κ₂ on Ran Q\*, and T ≤ (J₂+β₂)/(1−2w′).

*On Ran P\*.* There ⟨ν−H\*⟩ ≥ κ_P−w_P by min–max. Let x = w′(α²+2⟨T⟩). From ⟨T⟩ ≤ ⟨J⟩+β ≤ w_P+x+β, x ≤ (y+2w′w_P)/(1−2w′). So ⟨ν−H\*−(8/9)c(θ+θ²)ρ\*^{1/3}⟩ ≥ κ₃.

As in LB Theorem 2, with L₂ for L, E(P′)−E(P\*) ≥ 2n[κ₂(1−cL₂(4n₁)^{1/3})+κ₃] > 0 unless n = 0, that is P′ = P\*. But the energies are equal. ∎

**What the theorems do not say.**

- *Nothing about the ground state.* Another state far from P may have lower energy. The interval is for the minimum over 𝔅 only.
- *Other self-consistent states in 𝔅.* Under Theorem 3, a state γ ∈ 𝔅 with E(γ) ≤ E(P) that satisfies item 4 of Theorem 1 for its own operator is P\*. For (3) gives n(γ) ≤ n₁ and D ≤ n₁b, the proof of Theorem 2 uses nothing else, and the comparison above, made in both orders, would give E(γ) > E(P\*) > E(γ) [paper; argument of the attack report, section 5]. Such a state with E(γ) > E(P) is not excluded.
- *Closed shells only.* Spin-polarised states are not competitors. LB section 9 would be the place to start.
- *Larger periods*: see the next subsection.
- The model is a fixed pseudopotential with exchange only.

### Supercells

Fold crystal and projector into a supercell of 𝓛 primitive cells. n then counts pairs per supercell. For a folded trial P with the same κ, κ_P, β and with ω ≠ 0, ω² becomes 𝓛ω², while the first two tests of (2) keep n₀ bounded. So (2) fails for large 𝓛. Around the solution P\* itself ω is zero, and this does not happen. Theorem 4 and the example come from the attack report, section 6; we derived both again, and the second attack found no fault in them.

Let S̄₁ = sup_q Σ_G(1+|G+q|²)^{−2} and L̄₂ be L₂ with S̄₁ for S₁. Let C = sup_{k,x} 2P\*_k(x,x) and R\* = sup ρ\*^{1/3} ≤ C^{1/3}. C is finite: orbitals in Ran P\*_k are bounded in H¹ uniformly in k and ρ\*^{1/3} ∈ L⁹, so H\*ψ = eψ bounds them in H², hence in L^∞.

**Theorem 4 [paper].** Assume the hypotheses of Theorem 3 in the primitive cell. Let n_s > 0 satisfy

    cL̄₂n_s^{1/3} ≤ 1,     κ₂(1−cL̄₂n_s^{1/3}) + κ_P − w_P > (8/9)c[2R\*^{1/2}(Cn_s)^{1/6} + (Cn_s)^{1/3}].          (5)

Such n_s exist, and (5) does not contain 𝓛. In every supercell E(γ) > E(P\*) for every state γ ≠ P\* of the supercell with at most n_s excited pairs per supercell, where P\* is folded.

*Proof.* By the last test of Theorem 3, κ₂+κ_P−w_P ≥ κ₂+κ₃ > 0, so (5) holds for small n_s; it then holds for every smaller value. Folding gives the blocks of the old H\* at 𝓛 momenta. So the bounds of Theorem 3 stay: J₀ := H\*−ν−(8/9)cρ\*^{1/3} ≥ J₂ ≥ κ₂ and T ≤ (J₀+β₂)/(1−2w′) on Ran Q\*, and ν−H\* ≥ κ_P−w_P on Ran P\*. The folded 2P\*_k(x,x) is a mean of old ones, so it is ≤ C. In the same way S₁/Ω of the supercell is the mean of Ω^{−1}Σ_G(1+|G+q|²)^{−2} over 𝓛 values of q, so it is ≤ S̄₁/Ω. Let A, B, n ≤ n_s, ρ_A, ρ_B belong to γ and P\* in the supercell. From A_k ≤ (Tr A_k)P\*_k, ρ_A ≤ Cn. Put a = ρ_A/ρ\* ≤ 1 and b = ρ_B/ρ\*. The two cases in the proof of LB Theorem 2 (s ≤ 1: 1−s ≤ √b+a) give, for every e > 0, the loss density

    cρ\*^{4/3}h ≤ (8/9)cρ\*^{1/3}[(1+e)ρ_B + (1+1/e)aρ_A] + cρ_B^{4/3}.

Here ρ\*^{1/3}a ≤ ρ_A^{1/3} ≤ (Cn)^{1/3}, as a ≤ a^{1/3}. Where ρ\* = 0 the loss is cρ_B^{4/3}. With e₀ := ⨍Tr J₀B ≥ κ₂n, LB Theorem 2 bounds c∫ρ_B^{4/3} by cL̄₂n^{1/3}·2e₀. The off-diagonal term is zero and ∫ρ_A = ∫ρ_B = 2n, so

    E(γ)−E(P\*) ≥ 2n{κ₂(1−cL̄₂n^{1/3}) + κ_P − w_P − (8/9)c[eR\* + (1+1/e)(Cn)^{1/3}]}.

For e = (Cn)^{1/6}/R\*^{1/2} the last bracket is the one in (5). So the difference is positive unless n = 0, and then γ = P\*. ∎

Theorem 4 gives no radius per primitive cell: in that unit the radius is n_s/𝓛. It says nothing about a folded approximate P, which need not lie within n_s pairs of P\*: their distance, up to 𝓛n₁, grows with the supercell.

**Example [paper; constants in exact fractions, [`supercell_example.py`](../experiments/lda_certificate/supercell_example.py)].** *A radius per primitive cell, the same for all supercells, does not follow from the hypotheses of Theorem 3.* The potential is artificial: bounded and nonlocal, chosen to prescribe levels. Take the unit cube, N = 1, P the constant wave, ρ = 2. Choose V_k so that H_k is diagonal with level 0 on P, level 2 on the waves G = 2π(10j,0,0), 1 ≤ j ≤ m = 10¹⁵, and |G+k|²/2 ≥ π²/2 on the others. With ν = κ_P = ¼, κ = ½ and a large β, (1) holds: 2−¼−(8/9)c2^{1/3} > 0.92. As ω = 0, all tests of Theorems 1 to 3 hold for small n₀, and P\* = P. For odd L take the supercell of 𝓛 = L³ cubes and, at each k (common phase omitted), replace one occupied ψ by ψS,

    ψ = L^{−3}Σ_{|a_i|≤(L−1)/2} e^{2πia·x/L},     S = m^{−1/2}Σ_{j=1}^m e^{2πi·10jx₁}.

Both are normalised, ψ is in Ran P and ψS is at level 2. So n = 1 per supercell, and the linear term is 4. The change of density is δ = 2|ψ|²(|S|²−1).

- *Hartree.* The Fourier coefficients of δ are at most 2/L³. They sit at 2π(10he₁+a/L), 0 < |h| < m, |a_i| < L: at most 8L³ for each h, with |G| ≥ 18π|h|. So ½D(δ,δ) ≤ (16/(81π))Σ_{h≠0}h^{−2} = 16π/243 < 0.21.
- *Exchange.* Write the density as 2F. For |x₁| ≤ 1/(20m), |x₂|, |x₃| ≤ ½, sin t ≥ 2t/π gives |ψ|² ≥ (2/π)⁶ and |S|² ≥ (2/π)²m, and |ψ| ≤ 1, so F ≥ (2/π)⁸m. The loss density c2^{4/3}(F^{4/3}−4F/3+⅓) is nonnegative, and at least c2^{4/3}F^{4/3}/2 when F ≥ (8/3)³. So the loss is at least c2^{4/3}[(2/π)⁸m]^{4/3}/(20m) = (81·2³²m/(32000π³³))^{1/3} > 75.

The energy changes by less than 4+0.21−75 < −70, for every L. Per primitive cell the excitation is L^{−3} and the squared distance 2L^{−3}, which tend to 0. ∎

So a radius per supercell is uniform in 𝓛, and a radius per primitive cell is not in general. Open: whether the latter holds for a given crystal with a realistic potential, and a uniform statement that starts from a computed P instead of P\*.

## 5. From a finite check to (1)

**Lemma 1 [paper].** Let P_k have rank N, PJP ≤ −h on Ran P, and let level N+1 of J_k be ≥ t > −h. Then QJQ ≥ t − ‖QJP‖²/(t+h) on Ran Q.

*Proof.* J−t is negative definite on Ran P. For φ ∈ Ran Q put φ′ = φ−(PJP−t)^{−1}PJφ. It is orthogonal to Ran P in the form of J−t, so ⟨φ′,(J−t)φ′⟩ ≥ 0; otherwise J would have N+1 levels below t. The left side is ⟨φ,(J−t)φ⟩+⟨PJφ,(t−PJP)^{−1}PJφ⟩. ∎

This matters because the mesh check of the gap route (Lemma 7 of [`gap-route-general.md`](gap-route-general.md)) bounds level N+1, not QJQ. The cost is small [float, 2×2×2 mesh, `range.py`]: for helium at 40 Ry the margin κ+κ_P is 0.878 Ry and the lemma keeps 0.856 Ry. For argon at 25 Ry it is 0.283 and 0.253 Ry.

**The residual without S^{−1} (Lemma 2).** For polynomial U, P = US^{−1}U\* is in general only rational in k, so the exactness of a Gauss rule for polynomials cannot be used for ω². Write H = H_p + X, where H_p = T+V+V_H[ρ̃]−(4/3)cp has trigonometric polynomials ρ̃, p for ρ, ρ^{1/3}. Let D_s = (1−s)κ+s(T−β) with 0 ≤ s < κ/(κ+β), and D ≤ D_s the diagonal operator with |G+k| replaced by its minimum over the zone for each G; s is small enough that D > 0.

**Lemma 2 [paper; the algebra also tested: 20,000 random finite matrices, never violated, reached to within 3e-6 (script not kept); 3,000 in `tests/test_lda_certificate.py`].** Assume (1), and let U(k) have rank N, S = U\*U, ‖S−1‖ ≤ ε < 1, P = US^{−1}U\*. Let U and the N×N matrices Λ(k) be measurable in k, X real, and R_p := H_pU−UΛ. If the right side is finite,

    ω ≤ [κ/(1−ε) · ⨍Tr R_p\*D^{−1}R_p]^{1/2} + (½∫ρX²)^{1/2}.                              (6)

*Proof.* K ≥ QDQ on Ran Q, because K ≥ κ and K ≥ Q(T−β)Q. For a vector r, with v in the form domain of K (first supremum) and of D (second),

    ⟨Qr,K^{−1}Qr⟩ = sup_{v∈Ran Q} (2Re⟨v,r⟩−⟨v,Kv⟩) ≤ sup_v (2Re⟨v,r⟩−⟨v,Dv⟩) = ⟨r,D^{−1}r⟩.

As QU = 0, QH_pU = QR_p and (QH_pP)(QH_pP)\* = QR_pS^{−1}R_p\*Q ≤ (1−ε)^{−1}QR_pR_p\*Q. So ‖K^{−1/2}QH_pP‖²_HS ≤ (1−ε)^{−1}Tr R_p\*D^{−1}R_p. For X, K^{−1} ≤ 1/κ cancels the factor κ of ω², and ⨍‖XP‖²_HS = ½∫ρX². Add the two norms. ∎

Let V be a fixed multiplication potential or polynomial in k, and U, Λ polynomial in k. Then each entry of R_p is a polynomial of degree at most d = deg U + max(2, deg V, deg Λ), with deg V = 0 for a multiplication potential. D does not depend on k. So for a finite set of rows a Gauss rule with r points per coordinate is exact on a box if 2r−1 ≥ 2d. If the zone is cut into wedges that are mapped to a cube, add the degree of the Jacobian in that coordinate; `energy.py` of the gap route chooses its orders in this way.

To be enclosed for (6): ε; the finite sum; the sum over all rows outside the finite set, which are those of VU and also those of TU, UΛ, pU and V_H[ρ̃]U that the set does not cover; (½∫ρX²)^{1/2}, with its weight ρ; κ, β and s. None of them needs S^{−1}. If V depends on k in another way, as in argon, write V = V_pol+Y with V_pol polynomial in k and a proved bound of ‖Y_k‖ for every k. This adds (⨍‖Y_kP_k‖²_HS)^{1/2} ≤ √N sup‖Y_k‖ to (6). Values of V_k on a mesh alone prove nothing.

**The density.** With S = 1+F let ρ̃ be the density of U(1−F)U\*, a trigonometric polynomial. Its coefficients are exact if U is an exact polynomial in k and the moments of the zone are exact; otherwise they are enclosed. Since S^{−1}−(1−F) = F²S^{−1} ≥ 0, we have 0 ≤ ρ−ρ̃ ≤ ε²ρ with ε = sup‖F‖, so ρ ≤ ρ̃/(1−ε²), and ∫(ρ−ρ̃) = 2⨍‖F‖²_HS.

**Non-polynomial terms.** Let p be a trigonometric polynomial near ρ^{1/3} with p ≥ p_min > 0. Put d̃ = p³−ρ̃, which is exact or enclosed as ρ̃ and p are, and d = p³−ρ, so |d| ≤ |d̃|+ε²ρ. Then

    |p−ρ^{1/3}| ≤ |d|/p²,     0 ≤ ρ^{4/3} − [p⁴+(4/3)p(ρ−p³)] ≤ d²/(3p²).

(First: a³−b³ = (a−b)(a²+ab+b²). Second: the quotient of (τ^{4/3}−1−(4/3)(τ−1)) by (τ−1)² falls in τ and is 1/3 at τ = 0.) With S₀ = Σ_{G≠0}|G|^{−4} the errors are at most

- in (6): (½∫ρX²)^{1/2} ≤ (4/3)c[(½∫ρd̃²/p⁴)^{1/2} + ε²(½∫ρ³/p⁴)^{1/2}] + (4π/g²)N^{1/2}R³ε²; the last term is the Hartree part, from ‖V_H[f]‖₂ ≤ (4π/g²)‖f‖₂ and ‖ρ‖₂ ≤ R^{3/2}(2N)^{1/2};
- in (1), tested with p and ρ̃: (20/9)c·max(|d̃|+ε²ρ)/p_min² + 4π(S₀/Ω)^{1/2}ε²R^{3/2}(2N)^{1/2}. This is for the true P and Q. It does not allow U(1−F)U\*, which is not a projector, in place of P in the form tests; test on U with the metric S;
- in the exchange energy alone: −c∫ρ^{4/3} lies below −c∫[p⁴+(4/3)p(ρ̃−p³)], by at most c∫(|d̃|+ε²ρ)²/(3p²) + (8/3)c·max p·⨍‖F‖²_HS.

**The energy E(P) [paper].** Here P̃ = U(1−F)U\* replaces P in the one-body trace too, and this has an error even where ρ̃ = ρ. Let M_ν = U\*(H_p−ν)U, ‖M_ν‖ ≤ m̄ at every k, q = ⨍‖F‖²_HS, and B = 2νN + 2⨍Tr(1−F)M_ν − ½D(ρ̃,ρ̃) + (c/3)∫p⁴. Then

    −2m̄q/(1−ε) − c∫(|d̃|+ε²ρ)²/(3p²) ≤ E(P) − B ≤ 2m̄q/(1−ε) + (4π/g²)NR³ε⁴.                  (7)

*Proof.* Let f = ρ−ρ̃. Expand the Hartree energy at ρ̃ and the exchange energy at p³, with A ∈ [0, d²/(3p²)] the remainder above: E(P) = 2⨍Tr H_pP − ½D(ρ̃,ρ̃) + (c/3)∫p⁴ + ½D(f,f) − c∫A. As Tr(H_p−ν)P = Tr S^{−1}M_ν and S^{−1} = 1−F+F²S^{−1}, the first term is 2νN + 2⨍Tr(1−F)M_ν + 2⨍Tr F²S^{−1}M_ν, and the last part is at most 2m̄q/(1−ε) in absolute value. Use ‖f‖₂² ≤ 2Nε⁴R³. ∎

So 2m̄q/(1−ε), the frame term of `energy.py`, already holds every error linear in f: kinetic energy and V, D(ρ̃,f), (4/3)c∫pf and the charge. The term (8/3)c·max p·q must not be added again. A bound for T+V alone, 2 sup‖Π(T+V)Π‖q with Π the projector on |G| ≤ G_max, is also right, but it needs the Hartree and exchange terms on top and grows like G_max². With a trial density s in place of ρ̃ in H_p and B, ½D(ρ−s,ρ−s) replaces the last term, as in `energy.py`. An error Y_k of V adds 2N sup‖Y_k‖ at each end.

Bounds (6) and (7) were derived again by a blind reader of another model family, without a fault ([`attack-cuberoot.md`](../experiments/lda_certificate/attack-cuberoot.md)).

The constants M, R, ρ_min, n₀ may be crude. ρ^{−2/3} is not needed for Theorems 1 to 3. It enters with the weights U_ik of LB Theorem 5. There 1/p² may replace it if p³ ≤ ρ: this keeps (7b) of LB. If |d|/p³ ≤ q < 1, then (1−q)^{−2/3}/p² may, since ρ ≥ (1−q)p³. In both cases the weights grow, so (7a) of LB has to be tested with the larger ones.

## 6. Numbers and the choice of crystal [float]

`residual.py`, `tail.py`, `fields.py` and `conditions.py` in [`experiments/lda_certificate/`](../experiments/lda_certificate/README.md); 2×2×2 mesh, pseudopotentials as in LB. Energies in Ry, r² and ω² in Ry². Two inputs of Theorem 3 are guesses in this table: ζ = 10ω and j = 1 Ha. For the stored frame of helium both are replaced by proved bounds, ζ ≤ 0.012685 Ry (about 87 times the bound of ω) and j = β ≤ 31.6226 Ry; see section 7.

| | fcc helium (80 Ry) | argon (60 Ry) |
|---|---|---|
| margin κ+κ_P | 0.886 | 0.272 |
| M; ρ_min | 6.2; 3.0e-4 | 2.0; 1.3e-4 |
| best n₀ | 2.1e-4 | 1.1e-5 |
| largest ω² for Theorem 1 / 2 / 3 | 6.3e-6 / 5.0e-6 / 3.2e-7 | 3.2e-8 / 3.2e-8 / 2.5e-9 |
| r² from waves outside G_max | 28: 3.0e-6; 30: 4.9e-7; 32: 6.8e-8 | 19: 1.3e-7; 21: 5.0e-8; 24: 5.4e-8 |
| r² from cutting ρ^{1/3} at q | 20: 1.8e-11; 24: 4.4e-13; 30: 2.3e-15 (at 110 Ry: 4.0e-12; 5.5e-13; 5.9e-16) | 30: 3.6e-8; 42: 6.4e-9; 48: 3.4e-9 |
| at ω² = 1e-7 / 1e-8 | n₁ 5.9e-7, width 2.4e-7, g\* 0.81 | n₁ 1.0e-6, width 1.0e-7, g\* 0.19 |

**Helium.** Theorem 2 of LB (no weights) is enough. G_max = 32 (about 56 000 waves) meets all three theorems with a factor of about 4 in ω² even without the weights D_s. This counts only the waves outside G_max, at one k; the fit of the frame in k comes on top. Today's helium check already uses 37. ρ^{1/3} is harmless.

**Argon.** The unweighted margin is enough for (1). The residual is not: r² stops falling near 5e-8, because ρ has its minimum at the nucleus and ρ^{1/3} has a near-cusp there. The weights D_s damp the waves outside G_max, so argon may still pass Theorem 1, but the cut of ρ^{1/3} leaves no room at q = 30 and little at 42. A fixed smooth core density ρ_c ≥ 0 inside the exchange, −c(ρ+ρ_c)^{4/3}, would remove the cusp. It is a different model. The bounds on the exchange loss stay valid, because its Taylor integrand (4/9)c(1−t)(ρ+tδ+ρ_c)^{−2/3}δ² only gets smaller [paper]. The residual, the tests (1) and the absolute energy do not carry over: they must be computed again with the derivative −(4/3)c(ρ+ρ_c)^{1/3}.

**Diamond.** The unweighted margin is negative (−0.34 Ry), so (1) fails. Theorems 1 to 3 would have to be redone from LB Theorem 5, with a polynomial majorant of its weights at every k. The bound F₀ ≤ 0.55 leaves room, but n₀ ≈ 3.3e-6 asks for a residual of a few 1e-9 Ry² [estimate]. That is about the planned fine run without exchange (3.5e-9), so there is no room today.

If n₀ is too small in some crystal, there are two levers. One is a smaller ω. The other is L: at the best n₀ we have cLn₀^{1/3} ≈ 0.63 for both crystals, so L sets n₀, and n₀ grows like L^{−3}. Our L uses the crude β = max of −(J−T), about 16 Ha, so a better lower bound of J by the kinetic energy should help most [conjecture].

## 7. Plan for the program (fcc helium)

Every item is a finite list of rational or interval inequalities. Slack is from the floats above. The first four columns are the plan, with its estimates; the last one says what was done for the frame `fcc-exchange.xz`. All items are written.

| quantity | needed accuracy | method | cost | status |
|---|---|---|---|---|
| frame U, ρ̃, S, F; ε | ε ≤ 1e-3 | exact integers, Gauss quadrature in k of sufficient order | in the energy half | written: `margin.py`, `residual_bound.py`. ε ≤ 5.595e-5 |
| p, d̃ = p³−ρ̃, p_min > 0 | r² part ≤ 1e-9 Ry²; p_min/p_max ≈ 0.056 | cubes of polynomials by exact convolution; grid plus derivative bound | 45 to 62 s, 0.9 GB for the frame's density | written, attacked, repaired: `cuberoot.py`. Use q = 30: at q = 24 the density of the frame without exchange takes 8.6e-10 of the 1e-9 Ry², at q = 30 6.8e-11 |
| first term of (6), finitely many waves | ω² ≤ 1e-7 Ry² in all (limit 3.2e-7) | Lemma 2: `energy.py` of helium with R_p, potential V+V_H[ρ̃]−(4/3)cp, and the weights 1/D_G (new); Gauss order as in section 5 | 295 s, 0.85 GB measured without exchange; guess 2–4 times that | written: `residual_bound.py`, 5 CPU min and 1.3 GiB for all its parts. ω² ≤ 2.1432e-8 Ry² in all |
| inverse Gram matrix S^{−1} | a factor 1/(1−ε) | not computed: Lemma 2 needs only ε = sup‖F‖ from the row above | none | done: only ε is used |
| ρ−ρ̃ | adds about 2e-5 Ry to ω at ε = 1e-3, of 3e-4 [estimate] | 0 ≤ ρ−ρ̃ ≤ ε²ρ, in the bounds of section 5 for (6) and (1), and in (7) | seconds | written: `residual_bound.py` for (6) and (7), `margin.py` for (1) |
| tail of D^{−1}: waves beyond the finite set | small against 1e-7 Ry² | R_p = VU there if the finite set covers TU, UΛ, pU and V_H[ρ̃]U; decay of V_G, and D(G) grows like s|G|²/2 | seconds [estimate] | written: `residual_bound.py`. The rows are all those where U or VU has an entry; a bound covers what the cut potential leaves out |
| level N+1 of J, every k, infinite basis | slack 0.8 Ry | `gap.py`, Lemma 7, potential V+V_H−(20/9)cp | about 2 min (argon, measured) | written: `level.py`, called by `margin.py`. Level 2 of T+v_J, v_J without its mean, ≥ 0.56 Ry |
| top of PHP (κ_P), h, ‖QJP‖, ζ, j, every k | 0.05 Ry; ζ ≤ 10ω | κ_P, h, j on U with metric S, polynomial in k: mesh plus derivative bound; ζ and ‖QJP‖ from sup‖R_p‖/(1−ε)^{1/2} (for J likewise), rows outside the finite set and X included | minutes [estimate] | written: `margin.py`, 11 CPU min and 1.3 GiB for all its parts, κ_P ≥ 0.148453 Ry, ‖QJP‖ ≤ 0.396118 Ry; `residual_bound.py`, ζ ≤ 0.012685 Ry. That is more than 10ω, and enough. j = β needs no extra proof |
| Lemma 1, split κ, κ_P, ν; β | crude; β from max of −(J−T) | arithmetic | seconds | written: `margin.py`. κ ≥ 0.593815 Ry, β ≤ 31.6226 Ry |
| M, R, ρ_min | a factor 2 (M varied 4.0–7.4 between runs) | grid in (k,x) plus derivative bound, near vacuum relative to ρ | 10–30 min [estimate]; 4 min measured | written: `ratio.py`. No grid in k; M ≤ 10.394 |
| S_α/Ω, L, n₀, n₁, b | 1% | partial sum plus integral tail | seconds | written: `join.py` |
| E(P), both sides | 1e-8 Ry | (7): the terms of `energy.py` with −(4/3)cp in the potential, plus (c/3)∫p⁴ and the remainder; 4m̄q ≤ 1e-8 Ry needs q of about 1e-9 at m̄ ≈ 2 Ry | in the energy half | written: `residual_bound.py`. The interval is 1.12e-9 Ry wide |
| join: (2), (4), Theorem 3 | — | ball arithmetic | seconds | written: `join.py`. All tests hold, for n₀ = 1.4e-6 and for 2.2e-5 |

Total: about 20 CPU minutes and at most 2.9 GB, measured on one core, without making the frame and p. The plan said under 1.5 CPU hours and about 3 GB.

**Helium: done for this frame.** The aim was ω² ≤ 1e-7 Ry² and an interval of width about 2.4e-7 Ry plus the enclosure of E(P). Proved are ω² ≤ 2.1432e-8 Ry² and a width of 8.4e-8 Ry with that enclosure, and Theorem 3 applies. Proposed no-go for argon as the starting target, and for diamond until the weighted version is written.

Stop rules: (a) a proved M above about 30, where the term with η = √(Mn₀) uses up κ_P [estimate]; (b) p_min not provable at q = 30; (c) ω² above 3e-6 after the exchange term is included. In each case report the value and stop. None was met for helium: M ≤ 10.394, p ≥ 0.0654 at q = 30, ω² ≤ 2.1432e-8 Ry².

## 8. What was known

Searched on 2 January 2027; we give the statements as we read them. Conditional theorems exist. *We did not find* a crystal for which one is closed in the periodic continuum Kohn–Sham LDA model, nor a guaranteed energy interval for one. That is a statement about our search and about the work of others; our own result for a helium trial frame is in section 7.

- Wang and Yang (2026), [arXiv 2612.27284](https://arxiv.org/abs/2612.27284), Theorem P and C40: a conditional statement for the continuum. If 4β²qη ≤ 1 in their constants and the gap survives, a solution lies in an explicit ball. For silicon with provable constants the condition is missed by a factor 50 to 180 (C46). This is the closest result. We read their summary of the claims, not the proofs.
- Gontier, Lewin and Nazar (2021), [arXiv 2002.04963](https://arxiv.org/abs/2002.04963), Theorem 26 and Lemma 30: for a small exchange constant, a gapped global minimiser. The threshold is not computed.
- Dusson and Maday (2023), [arXiv 2303.01273](https://arxiv.org/abs/2303.01273), section 3, quoting a Newton–Kantorovich theorem: with γ the norm of the inverse derivative, ε the preconditioned residual and L the Lipschitz bound on the ball, 2γL(2ε) ≤ 1 gives a unique zero within 2ε. They make it computable for Gross–Pitaevskii equations. They give no such statement for Kohn–Sham.
- Cancès, Chakir and Maday (2012), [arXiv 1003.1612](https://arxiv.org/abs/1003.1612), Theorem 4.1, and Chen et al. (2013), [arXiv 1108.1891](https://arxiv.org/abs/1108.1891), Theorem 3.1: a priori convergence of discrete Kohn–Sham LDA solutions near a minimiser whose second variation is assumed coercive.
- Bordignon et al. (2025), [arXiv 2409.11769](https://arxiv.org/abs/2409.11769): guaranteed energy bounds for convex functionals. LDA exchange is not convex.
- Cancès, Dusson, Kemlin and Levitt (2022), [arXiv 2111.01470](https://arxiv.org/abs/2111.01470): practical error bounds by linearisation, not guaranteed.
- Anantharaman and Cancès (2009), Ann. IHP (C) 26, 2425: existence of minimisers for LDA and GGA-type models.

The compactness argument and the argument from the first variation to a projector are standard; see also [`minimiser-from-interval.md`](minimiser-from-interval.md).
