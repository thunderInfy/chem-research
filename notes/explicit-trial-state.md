# An explicit trial state for the upper bound of a crystal energy

2026-12-30. The enclosures of [rhf-local-psp.md](rhf-local-psp.md) ("the helium note", fcc, N = 1) and [nband-zone.md](nband-zone.md) ("the band note", hcp, N = 2) insert the unknown projector on the
occupied states in their upper bound. They must then bound its density over the zone, and for fcc helium this is 84 % of the width. A referee of the [paper](../papers/helium-crystal-energy/main.tex) pointed
out that one explicit state is enough. This note proves such a bound for N bands, says what it no longer needs, and estimates the width.

**Since then:** step A has been run in ball arithmetic. The certified upper bounds are −1.40580999 Ry per cell for fcc and −2.81185459 for hcp (section 10). With the older lower ends the widths are 53.1 and 45.3 µRy; sections 6, 7 and 9 are the estimates made before, left as they were.

**Result of the float test [estimate]: go.** All numbers of this table are floats, in µRy = 1e-6 Ry per cell. The rule fixed before the test: a certified run follows if the estimated width for fcc helium is at most 100 µRy at no more than 4 CPU h.

| fcc helium | grid | orbits | width, µRy | CPU h |
|---|---|---|---|---|
| certified interval, for comparison | 40³ | 1661 | 507.3 | 3.1 |
| **A:** order-1 upper bound, with the lower end −1.40586310 that is already certified | 14³ | 104 | **53** | 0.3 |
| A, finer | 20³ | 256 | 44 | 0.8 |
| **B:** both ends computed again on one grid, with the strip of [direct-strip.md](direct-strip.md) and R = 42/bohr | 24³ | 413 | **3** | 2.3 |

- Two bounds may come from different runs, since both are about the same infimum. The upper bound of A needs no gap, no count and no strip. Of its 53 µRy, 41.5 are the distance of the certified lower end from the energy.
- Order 0 does not pass on any grid within the budget: at m = 40 its kinetic term alone is 535 µRy.
- hcp helium at 21×21×13: about 46 µRy instead of 586 (section 7, few k-points).
- The hours are put together from timed parts and guesses; no checker had been timed then. B rests on float strips at 68 k-points. Section 9 has the parts.

Labels: **[proven]** the proof is complete here; **[tested]** by [`tests/test_explicit_state.py`](../tests/test_explicit_state.py); **[estimate]** floats that nothing certifies;
**[plausible]** an argument with a named gap. **[certified]**, only in section 10: a bound printed by the checker, given what 10.3 lists. A second model has read the proof of (8) and the checker; 10.3 says what that covers.

## 1. Setting

Units Ry and bohr. W is real, periodic, and bounded; H(k) = T_k + W with T_k = |D_k|², D_k = k + G. As in the earlier notes, the density of a state has the coefficients ρ_G = 2∫Tr(e^{−iG·x}γ_k) dk (zone mean, 2 for
spin), D(f, f) = κ sum_{G≠0} |f_G|²/|G|², and ‖f‖_C = D(f, f)^{1/2}. V is the ionic potential, V_0 = 0. For a fixed density ρ\* with ρ\*_0 = 2N let W = V + V_ρ\*.

**States.** Measurable k ↦ γ_k with 0 ≤ γ_k ≤ 1, ∫Tr γ_k = N and finite kinetic energy, as in the paper. If one insists on projectors, see "Symmetry" below. The infimum of the energy is E_inf, and for every state

    E(γ) = 2∫Tr H(k)γ_k dk − ½D(ρ\*, ρ\*) + ½‖ρ_γ − ρ\*‖_C².      (1)

This is an identity, so an upper bound of E_inf needs the three terms for one γ, and nothing about the spectrum of H.

**Grid and cells.** The grid is k_0 ∈ L_m/Λ\* with a lattice L_m ⊃ Λ\* that contains 0 and is mapped to itself by the point group. C is the Voronoi cell of 0 in L_m. The cells k_0 + C cover the zone once, up to faces,
which are null sets: the state may take any value there. C = −C, and SC = C for every orthogonal S that maps L_m to itself; a parallelepiped cell would not have the second property. ⟨ ⟩ is the mean over δ ∈ C.

**Trial vectors.** At a grid point k_0 take finitely many plane waves and matrices with N columns, X and Y_1, Y_2, Y_3, with

    X'X = 1,      X'Y_j = 0.      (2)

They may be any such matrices: whether they are good decides how large the bound is, not whether it holds. For δ ∈ C put

    U(δ) = X + sum_j δ_j Y_j,     Q(δ) = sum_ij δ_i δ_j M_ij,  M_ij = Y_i'Y_j,     P(δ) = U(δ)(1 + Q(δ))⁻¹U(δ)'.      (3)

*Order 0* is Y = 0, so P(δ) = XX' for all δ in the cell. In *order 1* the Y_j are approximate first-order correctors, Y_jb ≈ −2(H(k_0) − ε_b)⁻¹(1 − XX')D_j x_b.

**Admissible [proven].** By (2) U'U = 1 + Q, and Q(δ) = (sum δ_jY_j)'(sum δ_jY_j) ≥ 0. So 1 + Q is invertible for every δ, and P(δ) is an orthogonal projector of rank exactly N. It is a rational function of δ, so measurable, with values
on finitely many plane waves, so the kinetic energy is finite. No smallness of the cell and no gap is used. ∎ Vectors that do not fulfil (2) can be repaired, if Γ = X'X is invertible: X̂ = XΓ^{−1/2}, Ŷ_j = (1 − X̂X̂')Y_jΓ^{−1/2}, where X̂X̂' = XΓ^{−1}X'
(this changes the state to another explicit one). With XX' of the raw X instead, X'Ŷ_j = (1 − Γ)X'Y_jΓ^{−1/2}, in general not 0. All formulas below are for X̂ and Ŷ. The checker takes R with R'ΓR = 1 from a Cholesky factor in place of Γ^{−1/2}; that turns the N columns by a unitary matrix and changes no projector.

**Translation.** γ_{k+K} for K ∈ Λ\* is γ_k with the waves renumbered. This defines the state on the whole of k-space, and the choice of the representative of a cell plays no role.

**Symmetry [proven].** Let S be the group of the crystal (operations g = (S, t) that leave V and ρ\* unchanged). Take X, Y at one k_0 per orbit, choose for each other point of the orbit one g with g k_0 at that point, and set there

    X^g = gX,     Y^g_i = sum_j S_ij gY_j,     so that   U^g(Sδ) = gU(δ).      (4)

The correctors transform as a vector: δ·Y is what is invariant. As SC = C this fills the cell at Sk_0 with copies of the state in the cell at k_0, with the same energy, since H(Sk) = gH(k)g'. A stabiliser of k_0 would ask U to be invariant under it. We do
not ask that: let γ̄ be the mean of gγg' over the group. It satisfies 0 ≤ γ̄_k ≤ 1, so it is a state; (1)'s linear term is the same as that of γ, and its density is the symmetrised one. So *the sum over the grid is the sum over orbits with their sizes, and
the density is symmetrised*, as in the certified runs. ∎
*A projector at every k.* γ̄_k is a mean of at most |S| projectors P_s(δ). The energy and the finitely many density coefficients are integrals over C, so by Lyapunov's theorem on the range of vector measures there is a measurable
partition C = ∪C_s such that taking P_s on C_s gives the same integrals. So the bounds below also hold for states made of projectors only.

## 2. The energy [proven]

For δ ∈ C, H(k_0 + δ) = H + 2δ·D + |δ|² with H = H(k_0), D = D_{k_0}. Let A = X'HX and

    S_ij = sym[ Y_i'HY_j + 2(X'D_jY_i + Y_i'D_jX) ],     K_ij = S_ij − ½(M_ijA + AM_ij)  (symmetrised in ij),     K(δ) = sum δ_iδ_jK_ij.

K is a Hermitian form on ℂ³⊗ℂ^N, a 3N × 3N matrix. Let K_− ≥ 0 be any form with K + K_− ≥ 0, for instance its negative part.

**Theorem 1.**

    ⟨Tr H(k_0 + δ)P(δ)⟩  ≤  Tr A + N⟨|δ|²⟩ + ⟨Tr K(δ)⟩ + ⟨Tr Q(δ)K_−(δ)⟩,      (5)

and with a form K_+ ≥ 0, K = K_+ − K_−, the right side exceeds the left by at most ⟨Tr Q(K_+ + K_−)⟩. The first three terms need the second moments of C, the last one the fourth.

*Proof.* Tr HP = Tr (1 + Q)⁻¹U'HU. Q is even in δ and C = −C, so only the even part of U'H(k_0+δ)U counts. It is A + S(δ) + |δ|²(1 + Q): the terms δ·Y'HX and 2δ·X'DX are odd, and so is the cubic one, 2δ·(δ·Y)'D(δ·Y); |δ|²U'U = |δ|²(1 + Q). The last gives
N|δ|² exactly. With Z = Q(1 + Q)⁻¹, (1 + Q)⁻¹ = 1 − Z,

    Tr (1+Q)⁻¹(A + S) = Tr A + Tr S − Tr ZA − Tr ZS,     Tr ZA = Tr QA − Tr ZQA,     as Z = Q − ZQ.

Z commutes with Q, so Tr ZQA = Tr Z·½(QA + AQ), and S = K + ½(QA + AQ). The sum is Tr A + Tr K − Tr ZK. Now 0 ≤ Z ≤ Q, and K_±(δ) ≥ 0 as N × N matrices (the form at vectors δ⊗x), so −Tr ZK ≤ Tr ZK_− ≤ Tr QK_−, and
−Tr ZK ≥ −Tr ZK_+ ≥ −Tr QK_+, so the loss Tr QK_− + Tr ZK is between 0 and Tr Q(K_− + K_+). ∎

*Signs.* For exact eigenvectors and correctors y = δ·Y, with N = 1, K = −y'(H − ε)y ≤ 0: the second-order energy lowers N⟨|δ|²⟩ (the band is flatter than the free electron), the normaliser takes a part of it back, and the last term of (5) is that part.
For N > 1 K need not have a sign, not even with exact correctors, because of the terms between different levels: K_ab = −½[y_a'(H − ε_a)y_b + y_a'(H − ε_b)y_b]. That is why (5) takes the negative part and not |K|.

*Approximate correctors.* An error η in Y changes Tr K(δ) by Tr η'(H − A)η, second order, plus the product of η with the residual of the linear equation. So Y need not be accurate: 1e-5 in Y is 1e-10 δ² in the energy.

**Order 0:** the bound is Tr A + N⟨|δ|²⟩, with equality. For fcc, N = 1, ⟨|δ|²⟩ = 19e/(32m²), e = (2π/a)²: this is the referee's 19e/(16m²) after the factor 2 for spin, 5.35e-4 Ry at m = 40.

**Moments [proven, exact rationals in the code].** fcc: L_m is the lattice of integer triples all even or all odd, times √e/m; C is the truncated octahedron |x_i| ≤ 1, |x_1|+|x_2|+|x_3| ≤ 3/2, volume 4. The moments follow from
∫_{|x|_1≤1} x^p = 2^d ∏p_i!/(d + sum p_i)! (even powers) by cutting six pyramids off an octahedron. hcp: C is a hexagonal prism. With side s and height h, ⟨x²⟩ = ⟨y²⟩ = 5s²/24, ⟨x⁴⟩ = ⟨y⁴⟩ = 7s⁴/80, ⟨x²y²⟩ = 7s⁴/240, ⟨z²⟩ = h²/12, ⟨z⁴⟩ = h⁴/80, and z is independent of (x, y).
The tests compare both with direct sums over the polyhedra.

## 3. The density [proven]

The even part of P(δ) is X(1+Q)⁻¹X' + y(1+Q)⁻¹y' with y = δ·Y. By (1+Q)⁻¹ = 1 − Q + Q(1+Q)⁻¹Q, resp. 1 − Q(1+Q)⁻¹,

    ⟨P⟩ = P₂ + R,     P₂ = XX' + ⟨yy'⟩ − X⟨Q⟩X',     R = ⟨X Q(1+Q)⁻¹Q X'⟩ − ⟨y Q(1+Q)⁻¹ y'⟩.      (6)

P₂ needs second moments only: its density is that of the X, plus those of the Y_j, minus products of the x_a. R is a difference of two nonnegative operators.

**Theorem 2.** Let t > 0 and let c_w satisfy ‖(T+t)^{−1/2} w (T+t)^{−1/2}‖ ≤ c_w, T = T_{k_0}, for every real w with w_0 = 0 and sum |G|²|w_G|² ≤ κ (equations (12)', (13)' of the k-grid note give such a number). The density ρ_R of R satisfies

    ‖ρ_R‖_C ≤ 2c_w θ,     θ = ⟨Tr Q²X'(T+t)X⟩ + ⟨Tr Q y'(T+t)y⟩.      (7)

*Proof.* By duality ‖ρ_R‖_C is the supremum of sum w_Gρ_R,G = 2Tr wR over these w. Write R = R_1 − R_2. |Tr wR_i| = |Tr (T+t)^{−1/2}w(T+t)^{−1/2}·(T+t)^{1/2}R_i(T+t)^{1/2}| ≤ c_w Tr (T+t)R_i since R_i ≥ 0. With B = X'(T+t)X ≥ 0 and Q(1+Q)⁻¹Q ≤ Q²,
Tr (T+t)R_1 = ⟨Tr Q(1+Q)⁻¹Q B⟩ ≤ ⟨Tr Q²B⟩, and the same with Q(1+Q)⁻¹ ≤ Q for R_2. The density does not depend on the shift of k inside the cell, so T at k_0 serves for all δ. ∎

θ is a polynomial of degree 4 in δ, so again exact by fourth moments, and O(m⁻⁴). Only one c_w is used, and it needs no gap.

## 4. The bound and the width [proven]

**Theorem 3.** Let the grid, the cells and the vectors be as in section 1, w the weights of the orbits (sum 1), ū_exc the sum of the last three terms of (5). Then

    E_inf ≤ 2 sum w (Tr A + ū_exc) − ½D(ρ\*, ρ\*) + ½( ‖ρ₂ − ρ\*‖_C + 2 sum w c_w θ )²,      (8)

ρ₂ the symmetrised density of sum w P₂. At order 0: ū_exc = N⟨|δ|²⟩, θ = 0, and ρ₂ is the grid density of the trial vectors.

*Proof.* (1) for the state of section 1, Theorems 1 and 2 at each orbit, the triangle inequality, and that symmetrising does not increase ‖·‖_C. ∎

**The tail of V.** (8) holds with the full V in H. If a checker uses V^c, cut at |G| ≤ R, in H, the term 2∫Tr(V − V^c)γ_k = sum_{|G|>R} V_Gρ_G is left. γ is explicit with finitely many waves, so this is a *finite sum* that can be
computed: sum_{|G|>R}V_Gρ₂,_G plus at most 2τ ∑w⟨Tr Q² + Tr Q·y'y⟩ = 4τ sum w⟨Tr Q²⟩. It replaces 2Nτ on the upper side. On the lower side 2Nτ stays, and becomes small by a larger R.

**Rounding.** X, Y_j are integer matrices over a power of 2, so M, X'HX, S, the norms and the densities P₂ are exact integers or balls. The moments are rational. K_− need not be the exact negative part: take a float K_−, rounded, and test K_− ≥ 0, K + K_− ≥ 0 for 3N × 3N
matrices in ball arithmetic (N = 1: K_− = −K + (small)·1 or simply |K_−| from a 3 × 3 Gershgorin shift). Nothing about eigenvalues is asserted for the vectors.

**The lower bound does not change.** It is still 2⟨l⟩ − 2A_f − ½D(ρ\*, ρ\*) − 2Nτ, with the enclosure l of the levels, the gap, the count and the strip. With (8) the new width is

    2⟨ū − l⟩ + 2A_f + 2Nτ + tail(8) + 2 sum w ū_exc + ½( ‖ρ₂ − ρ\*‖_C + 2 sum w c_wθ )².      (9)

| step of the upper bound | needed the gap or the strip before | now |
|---|---|---|
| grid mean of the sum of levels against the zone mean, 2A_f | yes: strip | not used; the kinetic form in δ is exact |
| density of the trial vectors against the true states, alpha | yes: gap, residual (Temple) | not used |
| density over the zone against the grid, 2B | yes: strip | exact second moments and θ |
| tail of V, 2Nτ | no | finite sum |
| count of the levels, spectral gap | yes | not used. A wrong count would give a poor upper bound, not a false one |
| **lower bound**: l, count, gap, strip, 2A_f, 2Nτ | yes | **unchanged, all still needed** |

**The order [proven].** *Assume* W smooth enough that H(k) is analytic in k with values bounded relative to T (true for bounded W), a gap above band N at every k, exact X, exact Y_j, and ρ\* the ground-state density. Then the right side of (8) exceeds E_inf by O(m⁻⁴), and at order 0 by O(m⁻²) with ½‖·‖² of O(m⁻⁴).
*Proof.* With μ in the gap, Tr H(P(δ) − P_true) = Tr |H − μ|(P(δ) − P_true)², at H = H(k_0 + δ). P_true is analytic in δ, and its first-order term is yX' + Xy' with the exact correctors, the same as that of P(δ). So the difference is O(|δ|²) in the norm of (T+1)^{1/2}, uniformly in k_0, and its square
O(|δ|⁴). By Theorem 1 the bound is above the true mean by at most ⟨Tr Q(K_+ + K_−)⟩ = O(m⁻⁴). In the density the difference is O(m⁻²), and it is squared. ∎ (At order 0 replace O(|δ|²) by O(|δ|).)

*The second-order term of (5) in the zone mean.* N|δ|² + Tr K(δ) is the exact second-order change of the sum of levels, half its second derivative. The mean over the zone of a second derivative of a periodic function is 0, and the mean over the grid is that up to aliasing. So in the sum over k_0 this term
nearly cancels. The bound does not rely on this: it is a computed number, for the checker as for us. It has a practical side: *a wrong factor in the second moment is invisible in the total*. The tests therefore compare each k_0 separately with a quadrature over the cell.

## 5. Known answers [tested]

[`tests/test_explicit_state.py`](../tests/test_explicit_state.py), 12 tests, 3 s, on [`state.py`](../experiments/explicit/state.py), which is written for any dimension and N.

- *Free electron* in 1D: order 0 gives the mean of k_0² + h²/3 exactly, which is the mean of k² over the zone, 1/12; with half the second moment it is not.
- *Cosine potential*, N = 1 and 2, m = 16, 32, 64 against a zone mean on a fine grid: the bound holds, the excess falls as m⁻² at order 0 and m⁻⁴ at order 1.
- *Each k_0 on its own*, 36 cases with N = 1, 2 and 3, exact and disturbed vectors, against quadrature over the cell of Tr H(k_0+δ)P(δ) without any expansion: never below, and never more above than Theorem 1 allows. This also holds for vectors that are no eigenvectors.
- *Wrong formulas are caught*: the opposite sign of the linear terms 2X'DY, and a second moment 10 % too large or too small, leave the window that Theorem 1 allows in at least 18 of the 36 cases each (required by the test; the right formula: in none). With correctors of the wrong sign the state is still admissible, so the bound still holds, but the order m⁻⁴ is lost.
- *Density*: R computed directly is below (7), for the bound as an operator and not only for its density.
- *3D*: random Hermitian H, anisotropic box, N = 1 and 2, against product quadrature.

## 6. Float test: fcc helium [estimate]

[`crystal.py`](../experiments/explicit/crystal.py), results in [`experiments/explicit/results/`](../experiments/explicit/results/). W is built from the density ρ\* of the certificate `helium-40.json` and cut at 30/bohr as there. At each k of a grid: x by LOBPCG, Y_j by conjugate gradients, then the terms of (8).
The size of the cell enters only through its moments, so the k-means of one run serve every m. All in µRy, spin included, trial vectors to 600 Ry.

Excess of the bound (8) over the grid mean of 2Tr A − ½D(ρ\*, ρ\*):

| m | order 0: kinetic | order 0: density | order 1: 2nd order | order 1: 4th order | ‖ρ₂ − ρ\*‖_C | 2c_wθ | order 1: density | order 1: sum |
|---|---|---|---|---|---|---|---|---|
| 8 | 13380 | 6e-5 | 0.0016 | 91.7 | 5828 | 250 | 18.5 | 110 |
| 14 | 4368 | 6e-5 | 0.0005 | 9.78 | 1904 | 26.7 | 1.86 | 11.6 |
| 20 | 2140 | 6e-5 | 0.0003 | 2.35 | 934 | 6.40 | 0.44 | 2.79 |
| 30 | 951 | 6e-5 | 0.0001 | 0.464 | 416 | 1.26 | 0.087 | 0.55 |
| 40 | 535 | 6e-5 | 0.0001 | 0.147 | 235 | 0.40 | 0.028 | 0.17 |
| 60 | 238 | 6e-5 | 0.0000 | 0.029 | 105 | 0.079 | 0.006 | 0.035 |

‖ρ₂ − ρ\*‖_C and 2c_wθ are norms, times 1e6; half the square of their sum is the density term.

The width (9), with 2⟨ū − l⟩ = 1.1 from the certified run and, at R = 30, 2τ = 22.0 on the lower side. In the upper bound the tail of V is the finite sum of section 4, about 1e-5 µRy.

| m | 2A_f, strip of the certificate | 2A_f, direct strip | width: order 0, old strip | order 1, old strip | order 1, direct strip | order 1, direct strip, R = 42 | order 1 upper bound with the certified lower end |
|---|---|---|---|---|---|---|---|
| 8 | none | 1.2e7 | none | none | 1.2e7 | 1.2e7 | 152 |
| 14 | 1.5e7 | 1.1e4 | 1.5e7 | 1.5e7 | 1.1e4 | 1.1e4 | **53** |
| 20 | 8.6e4 | 30.2 | 8.8e4 | 8.6e4 | 56 | 34 | **44** |
| 30 | 990 | 0.0016 | 1964 | 1014 | 24 | 1.7 | 42 |
| 40 | 18.0 | 8e-8 | 576 | 41 | 23 | 1.3 | 42 |
| 60 | 0.008 | 2e-16 | 261 | 23 | 23 | 1.1 | 42 |

*Against the certificate:* the certified run has 4A = 36.7 and 4τ = 44.0; the same formulas give 35.9 and 44.0 here.
*Against the referee:* 0.23 µRy at m = 40 in a small basis. We get 0.17 at 600 Ry, and 0.23 at 300 Ry, where the trial density is farther from ρ\*.

**Why we trust the k-means.** The summands are smooth periodic functions of k, up to the finite set of waves, so their grid means converge exponentially.

| run | orbits | 2Tr A − ½D, Ry | mean 2nd-order coefficient | 4th order at m = 40, per spin | θ at m = 40 |
|---|---|---|---|---|---|
| 4³, 150 Ry | 8 | −1.40020275 | −1.6e-3 | 7.4429e-8 | 3.2028e-7 |
| 8³, 300 Ry | 29 | −1.40571740 | 2.1087e-5 | 7.33843e-8 | 3.13825e-7 |
| 14³, 300 Ry | 104 | −1.40571742 | 2.0716e-5 | 7.33845e-8 | 3.13827e-7 |
| 20³, 300 Ry | 256 | −1.40571739 | 2.0715e-5 | 7.33845e-8 | 3.13827e-7 |
| 8³, 600 Ry | 29 | −1.40582164 | 3.7e-7 | 7.33761e-8 | 3.13783e-7 |

1. 8³, 14³ and 20³ agree to 5 digits in the 4th-order term and θ, and to 4e-8 Ry in the energy.
2. The cutoff changes the 4th-order mean by 1e-4 of itself.
3. The mean of the 2nd-order coefficient is 0 in a complete basis (section 4). At one k it is of size 1, its mean is 2e-5 at 300 Ry and 4e-7 at 600 Ry. It falls with the cutoff and not with the grid: the set of waves depends on k, so the energy in the basis is not quite periodic. Times the second moment it is below 0.002 µRy.

*The cutoff of the trial vectors matters more than the grid.* 300 Ry instead of 600 raises the bound by 104 µRy. The certified run used 600 Ry, and a checker needs that too.

## 7. Float test: hcp helium [estimate, few k-points]

N = 2, ρ\* from `experiments/rhfhcp/rho.json`, 300 Ry, the prism of the 21×21×13 grid (336 orbits).

| | from 4×4×3, 8 orbits | from 6×6×4, 21 orbits |
|---|---|---|
| 4th order, both spins, µRy | 3.22 | 3.20 |
| θ | 6.90e-6 | 6.86e-6 |
| 2Tr A − ½D, Ry | −2.81162636 | −2.81164950 |

| part of the width at 21×21×13, µRy | certified | with order 1 |
|---|---|---|
| levels, 2⟨ū − l⟩ | 0.4 | 0.4 |
| grid, 4A → 2A_f | 72.2 | 36.1 |
| tail, 8τ → 4τ | 10.0 | 5.0 |
| density → 4th order + density | 503.2 | 3.2 + 0.8 |
| **sum** | **585.8** | **about 46** |

- The two k-grids agree to 0.5 % in the 4th-order term. Were it ten times larger, the width would still be below 80.
- The energies are converged neither in k (2e-5 Ry) nor in the cutoff (2e-4 Ry). They do not enter the width, but a real upper bound needs the cutoff of the certified run.
- 0.8 is computed with the 300 Ry mismatch of 3.6e-4 (certified: 1.8e-5) and with c_w = 1.35, because our float routine does not use the zeros that symmetry forces (certified: 0.683). Both make it too large.
- Order 0: the kinetic term alone is 3488.
- The certified lower end −2.81189987 can be kept here too, about 41 µRy below the energy. With an upper bound on 15×15×9 (4th order 12.8, density 2.8) the width would be about 57.

## 8. Other models

### Nonlocal pseudopotentials: upper bound [proven], for finite sums of separable projectors

H(k) = T_k + W + β(k)hβ(k)', with columns β(k)_G = p(k + G), p a polynomial times a Gaussian (GTH), h real symmetric of any sign ([nonlocal-scoping.md](nonlocal-scoping.md)). The state (3) is admissible as before, (1) holds with this H, and Theorem 2 does not involve H.
*What replaces the exact polynomial.* Only F(δ) = β(k_0+δ)'U(δ) is no longer a polynomial. Each entry is a sum over the finitely many waves of X and Y of p at real arguments, so smooth. Let B(δ) = F'hF, an N × N matrix. Its Taylor polynomial has odd terms, which the average removes ((1+Q)⁻¹ is even), a term B_0, which joins A, and a
second-order term, which joins S. The rest obeys

    ‖B(δ) − B_0 − B_1(δ) − B_2(δ) − B_3(δ)‖ ≤ b_4|δ|⁴,     b_4 = (1/24) sup over directions e and δ' ∈ C of ‖∂_e⁴B(δ')‖,

and since 0 ≤ (1+Q)⁻¹ ≤ 1 it adds at most N b_4⟨|δ|⁴⟩ to (5). b_4 is a finite sum of products of |∂^j p| and entries of X, Y, bounded on C by interval arithmetic. The correctors use the full velocity, −(H − ε)⁻¹(1 − XX')(2D_j + ∂_jV_nl)X; with others the bound holds and is worse. So order 1 gives O(m⁻⁴) again; at order 0,
with Y = 0, the odd term B_1 goes and b_2|δ|² with b_2 = ½ sup‖∂²B‖ is added. ∎ Not done: b_4 is not computed for any element, so whether it is small at a useful m is an **[estimate]** still to be made; Gaussians of width r_l ≈ 0.4 bohr have derivatives of order r_l^j, so nothing suggests trouble.
*The interval* needs a lower bound too, and there the conditions of the nonlocal note stay (the joint slope, (3)' without the diamagnetic inequality). There the strip fixes the grid, m = 87 for argon in the central case. The explicit state removes alpha and B from the width, not A_f, so **it does not by itself make argon affordable**. (Later, argon was done by the [gap route](gap-route-general.md), which has no k-grid: [T11](theorems.md#11-fcc-argon-by-the-gap-route).)

### LDA: upper bound [proven] under two explicit conditions, no lower bound

E(γ) = 2∫Tr(T+V)γ + ½D(ρ, ρ) + ∫e_xc(ρ). For any fixed ρ\* and any bounded v, with H = T + V + V_ρ\* + v,

    E(γ) = 2∫Tr Hγ_k − ½D(ρ\*, ρ\*) + ½‖ρ − ρ\*‖_C² − ∫vρ + ∫e_xc(ρ),      ρ = ρ_γ.      (10)

No convexity is used. The new term is ∫e_xc(ρ₂ + ρ_R). In L¹ of the cell ‖ρ_R‖₁ ≤ 2Tr R_1 + 2Tr R_2 ≤ 4⟨Tr Q²⟩, as y'y = Q. *Conditions:* (i) |e_xc′| ≤ ℓ on [0, ρ_max], where ρ_max bounds ρ₂ and ρ₂ + ρ_R (a sum of coefficients); this holds for LDA, where e_xc′ = v_xc is continuous and 0 at 0;
(ii) an enclosure of ∫e_xc(ρ₂⁺), ρ₂⁺ = max(ρ₂, 0), an integral over the cell of a function of a trigonometric polynomial. Then ∫e_xc(ρ) ≤ ∫e_xc(ρ₂⁺) + 4ℓ⟨Tr Q²⟩ (summed over the orbits; |ρ − ρ₂⁺| ≤ |ρ_R| as ρ ≥ 0). ∎ So E_LDA has an upper bound of the same kind with an extra O(m⁻⁴) + quadrature. The
order-m⁻⁴ statement holds if ρ\*, v are self-consistent and γ is close to a stationary state, since (10) is then stationary. *Two traps.* E_xc is not convex, so ρ must be the density of one state: the symmetrised density belongs to the mixed state γ̄, which is allowed in the class of section 1, and by the Lyapunov argument also to a state of projectors
(its density coefficients are finitely many). And (ii) costs a rigorous quadrature in 3D whose price we have **not** estimated.
*Lower bound: no.* It used D ≥ 0 in (1), that is, convexity in ρ. −∫ρ^{4/3} is concave. An LDA energy would have a proven ceiling and no floor.

### GGA: upper bound [proven] for PBE exchange, [plausible] with correlation; no lower bound

Now e_xc(ρ, ∇ρ), and ∇ρ_R is needed in L¹. For one orbital ‖∇|f|²‖₁ ≤ 2‖f‖‖∇f‖ (‖f‖‖(∇+ik)f‖ for the periodic part, since |∇|f|| ≤ |(∇+ik)f|), so ‖∇ρ_R‖₁ ≤ 4 sum_i (Tr R_i)^{1/2}(Tr T R_i)^{1/2} by the spectral decomposition of R_i and Cauchy–Schwarz, both O(m⁻⁴) by section 3. PBE exchange is −cρ^{4/3}F(s), s ∝ |∇ρ|/ρ^{4/3}. Its derivatives are
−(4/3)cρ^{1/3}(F − sF′) and, for ∇ρ, a constant times F′(s). F′, and sF′ up to a constant, are bounded, so exchange is Lipschitz in (ρ, ∇ρ) on 0 ≤ ρ ≤ ρ_max and the LDA argument goes through. For PBE correlation the derivatives are continuous where ρ > 0; if ρ₂ has a positive minimum larger than sup|ρ_R| they are bounded on the compact set that matters, and the argument is the same. Without
that minimum we have not checked them near ρ = 0: **[plausible]**. The quadrature is harder than for LDA. Lower bound: no, for the same reason.

## 9. Cost and design of a checker [estimate]

**What remains.** For the lower bound: the enclosure l of the levels, the count and the gap tests, A_f with its strip, and 2Nτ. 2A_f remains of 4A; the other half belonged to the upper bound. alpha, the density strip and its relative perturbation are gone. For the upper bound: none of these.

**Step A, the upper bound alone.** The lower end −1.40586310 stays as it is certified. A file has X and Y_j as integers for each orbit of 14³. Per orbit the checker computes the Gram matrices of (2), X'HX, Y_i'HY_j, Y_i'D_jX, X'(T+t)X, Y_i'(T+t)Y_j, c_w and the density of P₂; then K_− and, over all orbits, (8).

| CPU s per orbit at 600 Ry | | from |
|---|---|---|
| X and Y in floats, the search | 1.7 | measured here |
| products with W, 4 columns | 4 | residual of one column in the frozen checker, 1.0 |
| densities, 4 columns | 2 | the same, 0.5 |
| c_w | 0.5 | the same |
| rest, reading | 3 | guess |
| **sum** | **11** | 104 orbits: 0.3 CPU h, 256: 0.8 |

ρ\* need not change. Y enters to second order, so it can have fewer bits and perhaps fewer waves than X; not tried.

**Step B, both ends on one grid.** We take 20 s per orbit: the 11 above, the 6.7 of the certified run, and the rest for larger transforms at R = 42 and the constants of the direct strip. **This is a guess, good to perhaps a factor of 1.5.** τ is 1.1e-5 Ry at R = 30, 9e-8 at 34, 4e-10 at 38 and 8e-13 at 42.

| m | orbits | 2A_f, direct strip | 4th order + density | 2⟨ū − l⟩ + 2τ | width, µRy | CPU h at 20 s |
|---|---|---|---|---|---|---|
| 18 | 195 | 216 | 4.3 | 1.1 | 221 | 1.1 |
| 20 | 256 | 30.2 | 2.8 | 1.1 | 34 | 1.4 |
| 22 | 328 | 4.2 | 1.9 | 1.1 | 7.2 | 1.8 |
| **24** | 413 | 0.59 | 1.3 | 1.1 | **3.0** | 2.3 |
| 26 | 511 | 0.08 | 1.0 | 1.1 | 2.2 | 2.8 |
| 28 | 624 | 0.01 | 0.7 | 1.1 | 1.8 | 3.5 |
| 30 | 752 | 0.002 | 0.6 | 1.1 | 1.7 | 4.2 |

Within 4 CPU h 28³ is the narrowest. 24³ is nearly as good for two thirds of the time and leaves room for the guess. Beyond it the levels decide, that is, the cutoff of the trial vectors. With R = 30 a lower bound at 20³ would *not* improve on the certified one (2A_f = 30 against 18).

*Doubts about B.* The direct strip is taken from the k-points of 4³ and four more. 2A_f falls by a factor of 7 for each step of 2 in m, so a strip about 8 % smaller would cost one such step. [direct-strip.md](direct-strip.md) tested the strip at all 256 orbits of 20³; at 24³ nobody has.

**What is reused.** From the frozen `rhfpsp/kpoint.py`: the enclosed potential, the lists of waves, the integer convolution, the residual and the density averaged over the group. From the k-grid checker: c_w. From `rhfnband/zone.py`: the self-energy, the dual norm and, for B, the strip. All imported, none edited. `rhfnband` has no fcc model yet; B needs one.

**What must be trusted in addition,** for A: the moments (rationals), the forms M, S and K, the test of K_− ≥ 0 and K + K_− ≥ 0, θ, and the sum (8). In floats this is `state.py`, 151 lines for any N; we expect 200 to 300 in ball arithmetic. To keep it small: N = 1 to begin with, no code for the lower bound in the same file, and the tests of section 5 run on the ball version with the same wrong formulas to catch.

**Order of work.** A comes before B: 507 → 53 µRy with the least code and a third of a CPU hour. Then the upper bound for hcp. B only if a width of a few µRy has a use: the error of the model itself (pseudopotential, no exchange) is not bounded by any interval here and does not become smaller.

## 10. Step A, done: the certified upper bounds [certified]

The model is the one of the [helium note](rhf-local-psp.md) and the [band note](nband-zone.md): no exchange, no correlation, a local pseudopotential, clamped nuclei, and two constants left out. These numbers are not the energy of solid helium.

### 10.1 fcc helium, 14³, trial vectors to 600 Ry

    −1.40586310  ≤  E_inf  ≤  −1.40580999  Ry per cell,   width 5.311e-5 Ry.

The lower end is that of the helium note, from another run; this run gives the upper end alone. Before: −1.40535577, width 5.074e-4.

| part of the width, µRy | value | label | expected in section 6 |
|---|---|---|---|
| kept lower end: 2Tr A + 2nd order − ½D(ρ\*, ρ\*) = −1.40582164 minus the lower end | **41.5, 78 %** | [estimate], a rounded float of the output | 41.5 |
| 4th order | 9.779 | [certified] in the sum, printed rounded | 9.78 |
| density, ½(2242.5 + 32.3)²·u·1e-6, the two scaled norms times 1e6, u = 0.72094 Ry | 1.865 | the same | 1.86 |
| rounding of W, 2nδ | 0.0009 | the same | not there |
| tail of V | 0.0002 | the same | 1e-5 |
| **sum** | **53.1** | | 53 |

A finer grid could remove at most the last 11.6. The rest needs a better lower end.

The check did all 104 orbits itself, in one run: it took no row from an earlier log (the output says 0).

**Once more, with the repaired checker** (31 December 2026, `check.py` with sha256 `55c9b2fe26f6c5a6ce7fadf33bd51b6daba9637dfd5771b4b49b46028e89073e`, the same machine and the same vectors, an empty log). It computed all 104 orbits, 378 CPU s, and gives the same bound, not only in the digits above but as an exact fraction. The result of each orbit (level, second and fourth order, density) equals the old one exactly. The key is another one, because the source files are part of it. The stored output is still that of the first run.

### 10.2 hcp helium, 21×21×13, trial vectors to 700 Ry

    −2.81189987  ≤  E_inf  ≤  −2.81185459  Ry per cell,   width 4.528e-5 Ry.

The cell has two atoms. The lower end is that of the band note, from another run and rounded outward; this run gives the upper end alone. Before: −2.81131410, width 5.858e-4.

| part of the width, µRy | value | label | expected in section 7 |
|---|---|---|---|
| kept lower end: 2Tr A + 2nd order − ½D(ρ\*, ρ\*) = −2.81185839 minus the lower end | **41.5, 92 %** | [estimate], a rounded float of the output | 41.5 (levels, grid and tail) |
| 4th order | 3.204 | [certified] in the sum, printed rounded | 3.2 |
| density, ½(893.2 + 7.9)²·u·1e-6, the two scaled norms times 1e6, u = 1.44187 Ry | 0.585 | the same | 0.8, from a float routine that makes it too large |
| rounding of W, 2nδ | 0.0085 | the same | not there |
| tail of V | 0.00001 | the same | not there |
| **sum** | **45.3** | | about 46 |

A finer grid could remove at most the last 3.8. The rest needs a better lower end.

The check did all 336 orbits itself, in one run: it took no row from an earlier log (the output says 0), and all 336 rows of the log have the key that the output shows.

### 10.3 What it rests on, cost and limits

**What must be trusted:**

1. the proofs of sections 1 to 4 (theorem 3), which a second model has read, see below;
2. the checker: [`check.py`](../experiments/explicit/check.py) and [`bound.py`](../experiments/explicit/bound.py), 717 lines, and the files of `rhfpsp`, `rhfnband`, `rhfhcp` and `rhfblock` that they load. The second model read the version of 691 lines that made the two runs. The repairs made since then (below) have not been read by anybody else. The tests ([`test_explicit_check.py`](../tests/test_explicit_check.py), [`test_explicit_bound.py`](../tests/test_explicit_bound.py)) are by the same author;
3. python-flint and FLINT, numpy's integer arithmetic, and Python;
4. for these two bounds, no log of an earlier run: all 104 and all 336 orbits were computed in the run that printed the bound. Since the repairs the program says PROVEN only in that case. With rows from a log it ends with UNKNOWN, gives their number and says that the bound rests on the log too: key and checksums find damage and mixed runs, not a forgery;
5. for the two intervals also the lower ends, which come from other runs with other checkers. What those rest on is in the helium note and the band note.

The search for the vectors is *not* on this list: the checker takes any integers with 4N columns, and poor ones only raise the bound.

**The reading.** On 30 December 2026 a language model of another family (OpenAI gpt-6.3-astra, effort high) read the proof of (8) and the checker, once, in a clean room without a web search. It had only the files it was given: this note, `check.py`, `bound.py`, `make.py`, `crystal.py`, `zone.py` and `load.py` of `rhfnband`, the two test files, and the output of the fcc run.

- *What it did.* It derived (8) again, followed each term into the code, added up the printed parts of the fcc output and got the printed bound, and counted the 104 orbits and their sizes. It wrote its own program for a model with two plane waves in one dimension; there (8) was above the energy from diagonalisation on every grid it tried. That program used floats.
- *What it found.* No missing term, and no way to a false bound in a run that computes every orbit itself. With `--resume` and a log changed by hand, the program could print PROVEN for a false bound. There were smaller faults too: exit code 0 with `--only`, a file name printed raw, `true` taken for 1 in the file of ρ\*, a direct test on a state that is not the one bounded, and two slips in this note. All are repaired, each fault of the program and of the test with a test that failed before. Neither slip touched a number: the code makes Ŷ as in section 1 above, and the table in 10.1 had the right product but did not name the factor u.
- *What it could not do.* It did not have the files with the potential, the atoms and the symmetry, and no python-flint or numpy. So it did not check those files, did not run the checker or its tests, and computed no helium. Its result was conditional on the scaling of κ, W, δ and τ in these files.
- **A reading is not an independent derivation or implementation.** The reader had our proof and our code in front of it, and can miss what we missed. Nobody has written a second checker for (8).

**The scaling, checked by us** [by reading, and tested in floats with formulas typed in again]. `rhfpsp/kpoint.py` (fcc) and `rhfhcp/kpoint.py` (hcp), with u = (2π/a)² Ry and Ω the volume of the cell:

- κ = 8π/(Ωu) in Ry in both, since |G|² = u|n|²; for fcc it is written 8/(πa). Values: 0.344119 and 0.086030. The checker divides by u once more, for energies in units of u.
- W is stored as integers times 2^−44, *already divided by u*: (V_G S_G + κρ_G/|n|²)/u. We compared one G of each symmetry class, where |V_G| > 1e-6 Ry: 665 and 2193 values agree to 4e-8 of V_G. For hcp this fixes |S_G| only as one of 0, 1, √3 and 2, not which. δ, the sum of the rounding errors of W, is therefore in units of u too: 6.4e-10 and 1.5e-9.
- τ, the sum of |V_G| outside the cut, is in Ry: 1.100e-5 and 1.250e-6. The checker divides it by u, once.
- So the sum (8) is in units of u, and one factor u at the end gives Ry. This is what the checker does.

**Cost.** One process, `OMP_NUM_THREADS=1`, Python 3.12.15, numpy 2.5.5, python-flint 0.9.0.

| | orbits | search for the vectors, CPU s | checker, CPU s | per orbit in the checker, CPU s | together, CPU h | peak memory of the checker, MB |
|---|---|---|---|---|---|---|
| fcc, 14³, 600 Ry | 104 | 116 | 371 | 3.6 | 0.14 | 236 |
| hcp, 21×21×13, 700 Ry | 336 | 1346 | 4929 | 14.7 | 1.74 | 483 |

The search for the hcp vectors ran in two parts, because it was stopped and resumed: orbits 0 to 31 (105 CPU s, the sum of the times printed per orbit) and orbits 32 to 335 (1241 CPU s). The checker ran once over all 336 and reused no row of an earlier log.

The machine was shared with other work, and the time per orbit varies by up to a factor of 1.7 within a run.

**Limits.**

- The numbers are energies of a model (above), without the ion-ion energy and the G → 0 constant.
- Only the upper ends are from here. In both intervals most of the width (78 and 92 %) is the distance of the older lower end from the energy.
- The parts of the width are rounded floats that the checker prints for information. Certified is the sum, that is, the upper end.
- Nobody has derived the bound independently or programmed it a second time. The hcp run has not been repeated. The fcc run has been, by us, on the same machine and from the same vectors (10.1). Neither has been repeated on another machine.

### 10.4 Per atom: fcc against hcp

Electronic energy per atom in Ry, rounded outward; for hcp it is half of the energy per cell:

| | lower end | upper end |
|---|---|---|
| fcc | −1.40586310 | −1.40580999 |
| hcp | −1.40594994 | −1.40592729 |

E_hcp/2 − E_fcc, in µRy per atom:

| | from | to | float estimate ([fcc-hcp-helium.md](fcc-hcp-helium.md)) |
|---|---|---|---|
| electrons only | −139.9 | −64.2 | −107.44 |
| with the ion-ion energy | −41.8 | +34.0 | −9.25 |

- **With the ion-ion energy the intervals of this table do not separate hcp from fcc; with the later lower end for fcc they do.** That end is −1.4058228752 ([fcc-lower-strip.md](fcc-lower-strip.md)), and the ion-ion energies are now enclosed. Together they put hcp below fcc by at least 6.230373 and at most 41.750602 µRy per atom in this model [certified] (T9c in [theorems.md](theorems.md), [ion-ion.md, section 6.2](ion-ion.md#62-the-decision)). The rest of this section is about the table. This is the comparison that says which crystal is lower in the model, and 0 lies inside the interval. The ion-ion energy is 98.191 µRy per atom higher in hcp ([tested] in that note, a float without a certificate).
  The constant left out at G → 0 is the same per atom in both crystals and cancels.
- **For the electrons alone they do separate** [certified, given 10.3]: the electronic energy per atom is lower in hcp, by at least 64 µRy. The old upper end of hcp, −1.40565705 per atom, lay above the lower end of fcc and did not show this. By itself it does not say which crystal is lower.
- *What would decide [estimate, written before the later end for fcc, which meets it].* With the upper end of hcp from here, a certified lower end for fcc above −1.40582910 Ry would put hcp lower in the model, once the ion-ion difference is enclosed too. That is 34 µRy above the lower end we have and about 7 µRy below the float energy −1.4058217.

Which structure real helium takes is another question, and these numbers do not answer it.
