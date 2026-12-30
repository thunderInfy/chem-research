# The k-grid error in 3D: a proof with usable constants, its cost, and one certificate

2026-12-28. Extends [rhf-kgrid-1d.md](rhf-kgrid-1d.md) ("the 1D note") to the crystals of [rhf-3d.md](rhf-3d.md). Section 8
has a certificate for one of them, *ionic*, which was chosen because it is easy: its gap is about 19 times its band width.

Labels: **[proven]** on paper here, **[tested]** in floats on random draws, **[estimate]** float numbers that nothing certifies,
**[conjectured]** neither. The float script is [`estimate3d.py`](../experiments/rhf1k/estimate3d.py). Sections 1 to 3
have had a second reader, who found no error. The additions at the end of section 3 were read separately, line by line and together
with the checker `check.py`, again with no error found. These readings were done within the team; there has been no outside review.

## 1. The problem

fcc lattice Λ with cubic constant a_0, reciprocal lattice Λ*, N electron pairs per cell, V a finite real trigonometric sum with
V_0 = 0. A state is a measurable map k ↦ gamma_k on the Brillouin zone with 0 ≤ gamma_k ≤ 1, ∫ Tr gamma_k = N (∫ is the mean over the
zone) and finite kinetic energy. With rho_G = 2 ∫ Tr(e^{−iGx} gamma_k),

    E(gamma) = 2 ∫ Tr[(D_k² + V) gamma_k] + ½ D(rho, rho),    D_k = −i∇ + k,    D(f, g) = kappa sum_{G≠0} conj(f_G) g_G / |G|²,

and E_inf is its infimum. In D, |G| is in units of 2π/a_0 and kappa = 8/(π a_0), as in rhf-3d.md. For a trial density rho,
W = V + V_rho and H(k) = D_k² + W.

**Dual norm.** |x| = sqrt(D(x, x)) is the largest value of the pairing sum_G conj(x_G) w_G over real w with w_0 = 0 and

    sum_{G≠0} |G|² |w_G|² / kappa ≤ 1.      (1)

Trigonometric polynomials w are enough, since they are dense. So every w below is a bounded function and raises no domain questions.

**Sandwich [proven].** If for every real k exactly N levels of H(k) lie below mu and none equals mu, then with f(k) their sum and
P(k) their projector

    2 ∫ f − ½ D(rho, rho)  ≤  E_inf  ≤  2 ∫ f − ½ D(rho, rho) + ½ |rho_P − rho|².      (2)

The 1D proof carries over except for one step. It used |rho_G| ≤ 2N to see that D(rho_gamma, rho_gamma) is finite. In 3D this follows
from (4): |2 ∫ Tr(w gamma_k)| ≤ 2 c_w ∫ Tr[(D_k² + t) gamma_k] for every w with (1).

## 2. The two new constants

**Kinetic energy without sum|W_G| [proven].** For 0 < a < 1 let b be a number with

    (1 − a) D_0² + W ≥ −b      at k = 0.      (3)

Then the same holds at every real k, hence a |D_k u|² ≤ <u, (H(k) + b) u>.

*Proof.* Diamagnetic inequality: |∇|u|| ≤ |(∇ + ik)u| almost everywhere, and |u| is periodic. So
(1 − a)|D_k u|² + <u, W u> ≥ (1 − a)|∇|u||² + <|u|, W|u|> ≥ −b |u|². ∎

So this takes **one** inertia count in total for each a in use, not one per grid point. W must be a real function and the space the full
one: plane waves cut off at a different sphere for each k do not have the property (section 4).

Put M = mu + b. M > 0, because H(k) + b ≥ aD_k² ≥ 0 and H(k) has a level below mu.

**The density constant [proven].** Let t > 0, T = D_k² + t and

    L_k(G) = sum_{K ∈ k+Λ*} 1 / ((|K|² + t)(|K+G|² + t)),    c_w = sup_k sup_{G≠0} sqrt(kappa L_k(G)) / |G|.

For every w with (1),

    ‖T^{−1/2} w T^{−1/2}‖  ≤  ‖T^{−1/2} w T^{−1/2}‖_HS  ≤  c_w.      (4)

*Proof.* The matrix element between K and K' is w_{K−K'} / sqrt(T_K T_K'). So the squared Hilbert–Schmidt (HS) norm is
sum_G |w_G|² L_k(G) ≤ c_w² sum_G |G|² |w_G|² / kappa. The sum L converges in 3D, like sum 1/|K|⁴. ∎

By Cauchy–Schwarz L_k(G) ≤ L_k(0), so only finitely many G can attain the supremum. The computable bound is (13) below. A checker
needs it at the grid points only; the supremum over all k is used just for finiteness in (2). For a_0 = 8 bohr **[estimate]**:

| t (Ry) | 0.25 | 0.5 | 1 | 2 | 4 | 8 |
|---|---|---|---|---|---|---|
| c_w | 0.957 | 0.806 | 0.692 | 0.596 | 0.510 | 0.434 |

**This replaces the Sobolev inequality we had planned to use.** That route needs a numerical L⁶ constant on the cell for the mean-zero
w, and another inequality for u, which is not mean-zero. rhf-3d.md is no source for it: the constant there is only said to be finite.
(4) needs no constant from outside. We did not work out which route gives the smaller number.

## 3. The proof

At each grid point k_0 let exactly N levels of H(k_0) lie below mu and none in (mu − g, mu + g). Let C = c w with w as in (1), c complex,
and rel = |c| c_w. In the 1D note C was bounded by ‖C‖ ≤ r. Here (4) bounds it relative to the kinetic energy.

**Lemma 1 (gap in a ball) [proven].** Let ζ be a complex vector, s = |ζ|, Y_g = (g + M)/a, and

    phi = g − s² − 2 s sqrt(Y_g) − rel (Y_g + t) > 0.      (5)

Then H(k_0 + ζ) + C has no spectrum on Re z = mu and exactly N eigenvalues, with algebraic multiplicity, to the left.

*Proof.* As in 1D take S = sgn(H(k_0) − mu), a unit vector u, X = <u, |H(k_0) − mu| u> ≥ g, and Y = (X + M)/a. S commutes with H(k_0),
so (3) gives |D u|² ≤ Y **and** |D S u|² ≤ Y. The second one is new. The relative bound needs it, since by (4)
|<Su, C u>| ≤ rel |T^{1/2} S u| |T^{1/2} u| ≤ rel (Y + t). With H(k_0+ζ) = H(k_0) + 2ζ·D + ζ·ζ and Re z = mu,

    Re <Su, (H(k_0+ζ) + C − z) u>  ≥  X − s² − 2 s sqrt(Y) − rel (Y + t).

*Monotonicity.* X = aY − M, so as a function of q = sqrt(Y) the right side is (a − rel) q² − 2 s q − (M + s² + rel t). Its constant term
is negative. If its value phi at q_g = sqrt(Y_g) is positive, then a − rel > 0, and this convex parabola has exactly one positive root,
which lies below q_g. It increases from there on, so it is at least phi for all X ≥ g. The rest is as in 1D: index zero, and the count N
is constant along (τζ, τC), 0 ≤ τ ≤ 1, by the box of Lemma 2. ∎

No side condition on s is needed. The largest s for given a, rel, t is sqrt(Y_g + g − rel (Y_g + t)) − sqrt(Y_g).

**Lemma 2 (box) [proven].** Let z = k_0 + x + iy with |x| ≤ h, |y| ≤ η, let A = a − rel > 0, and let e be an eigenvalue of H(z) + C with
Re e ≤ mu. With R_1 = (h + sqrt(h² + A (M + η² + rel t))) / A,

    −b − η² − rel t − h²/A  ≤  Re e  ≤  mu,      |Im e|  ≤  2 η R_1 + 2 h η + rel (R_1² + t).      (6)

*Proof.* Let u be the unit eigenvector and K = |D u|², with D taken at the grid point k_0, where c_w is known. <u, D u> is real, so
mu ≥ Re e ≥ aK − b − 2h sqrt(K) − η² − rel (K + t). This is a quadratic inequality for sqrt(K) and gives sqrt(K) ≤ R_1. The minimum of
A K − 2h sqrt(K) is −h²/A. The imaginary part is 2y·<D> + 2x·y + Im <C>. ∎

**Strip and aliasing [proven].** The m×m×m grid is a bcc lattice with covering radius h = (√5/2)(2π/a_0)/m. If (5) holds for
s² = h² + η², the strip |Im z| ≤ η has the gap, and with it every real k. Let R_box be the half-diagonal of (6) and f_C the sum of the N
eigenvalues. Its Fourier coefficient at R ∈ Λ, R ≠ 0, is at most N R_box e^{−η|R|}: shift the contour by η along R. The grid keeps
R ∈ mΛ, so

    |<f> − ∫ f|  ≤  A_f := N R_box sum_{R∈Λ, R≠0} e^{−η m |R|}      (with rel = 0),      (7)

where < > is the grid mean. The grid error of Tr(w P) is the derivative at c = 0 of the grid error of f_C. Cauchy on |c| < rel/c_w gives

    |<Tr(w P)> − ∫ Tr(w P)|  ≤  B := (c_w / rel) N R_box sum_{R≠0} e^{−η m |R|},      (8)

with its own (η, a, t, rel > 0). The argument runs once per w, not once per G, and the bound is the same for every w. So B bounds the dual
norm directly and no sum over 1/|G|² appears. This was the open step of the 1D note.

**Trial vectors [proven].** Let Q = P~ − P at a grid point and e = u − l ≥ Tr(|H − mu| Q²). Put beta = (Y_g + t)/g and
tau = (M − g)/a + t. Then T ≤ beta |H − mu| as forms, and T ≤ tau on the occupied space. The norm of the difference of the two grid
densities is at most

    alpha = 2 c_w < beta e + 2 sqrt(beta tau e) >.      (9)

*Proof.* The diagonal blocks of Q have a sign, and Tr(|H − mu| · ) over their moduli adds up to at most e. So they contribute at most
c_w beta e. For X = (1−P)QP, Tr(X* T X) ≤ beta e. The HS norm of T^{1/2} X P T^{1/2} is at most sqrt(beta e) sqrt(tau). Pair it with
T^{−1/2} w T^{−1/2} and use (4) in the HS norm. This is why no factor N appears. ∎

This goes like sqrt(e) and is not small. A sharper version keeps the occupied states:

    alpha ≤ 2 c_w beta <e> + 4 sqrt(beta c_P <e>),      c_P = max over w in (1) of < Tr(P w T^{−1} w P) >.      (10)

*Proof.* |Tr(P w X)|² ≤ Tr(P w (1−P)|H−mu|^{−1}(1−P) w P) · Tr(X* |H−mu| X), and |H−mu|^{−1} ≤ beta T^{−1}. Then Cauchy–Schwarz over the
grid. ∎

c_P is the largest eigenvalue of a matrix in G. It contains the unknown P, but sqrt(c_P) ≤ sqrt(c_P~) + c_w sqrt(beta <e>) by (4), and
G above a cutoff can be bounded by (4) restricted to them. So a checker could verify (10) with one more inertia count, on a matrix that
takes some work to assemble.

**Enclosure [proven].**

    2<l> − 2A_f − ½D(rho, rho)  ≤  E_inf  ≤  2<u> + 2A_f − ½D(rho, rho) + ½ (|rho~ − rho| + alpha + 2B)²,

    width = 4A_f (k-grid) + ½(…)² (density) + 2<u − l> (linear).      (11)

**What a checker needs:** the counts at every grid point, one count for (3) for each a in use, c_w with its tail, and the arithmetic of
(5)–(11).

**No step fails.** The price is a gap that must be large against the grid spacing, as in 1D.

### Additions for the checker

Written after the second reading of the rest, and read separately by a second reader, who found no error.
Vectors of Λ* and k are now in units of 2π/a_0 and unit = (2π/a_0)², so
the kinetic energy is unit |K|². Λ* is the set of integer triples that are all even or all odd: volume 4 per point, covering radius
c = √5/2.

**Tail of L [proven].** Let k be a real vector, G ∈ Λ*, r > 0 and s = r − 2c − |G| > 0. Then

    sum_{K ∈ k+Λ*, |K| > r} 1 / ((unit |K|² + t)(unit |K+G|² + t))  ≤  (π / unit²) (1/s + c'/s² + c'²/(3 s³)),    c' = c + |G|.      (12)

*Proof.* Drop t. For y in the Voronoi cell of K, |K| ≥ |y| − c and |K+G| ≥ |y| − c − |G| = |y| − c', and |y| > r − c > c'. So the term is
at most 1/(unit² (|y| − c')⁴) at every y of the cell. The cells are disjoint, have volume 4 and lie in |y| > r − c. So the sum is at
most (1/4) ∫_{|y| > r−c} dy / (unit² (|y| − c')⁴) = (π / unit²) ∫_s^∞ (x + c')² / x⁴ dx, with x = |y| − c'. ∎

**A computable c_w [proven].** Let U_k(G) be the finite sum over |K| ≤ r plus the right side of (12), and let 𝒢 ∪ −𝒢 be all the G ∈ Λ*
with 0 < |G|² < 8 (8 vectors with |G|² = 3 and 6 with |G|² = 4). For one k from each symmetry orbit of the grid let

    c_k² = kappa max( max_{G ∈ 𝒢} U_k(G)/|G|²,  U_k(0)/8 ).      (13)

Then sqrt(kappa L_k(G))/|G| ≤ max_k c_k for **every** grid point k and **every** G ≠ 0.

*Proof.* Fix k first. |G|² takes the values 0, 3, 4, 8, ... on Λ*: odd triples have |G|² ≡ 3 mod 8, even ones |G|² ≡ 0 mod 4. If
|G|² ≥ 8, then L_k(G)/|G|² ≤ L_k(0)/8 ≤ U_k(0)/8. Otherwise G or −G is in 𝒢, and L_k(−G) = L_k(G) by the substitution K → K + G. This
covers all G for that k. Now let k' be another grid point, k' = σk + G' with a symmetry σ and G' ∈ Λ*. L_{k+G'} = L_k, because the sum
runs over k + Λ*, and L_{σk}(G) = L_k(σ⁻¹G), because σ is orthogonal and maps Λ* to itself. Since all G were covered for k, they are
for k'. ∎

The quantity that enters Lemmas 1 and 2 and (9) is the supremum over G at the grid point in question, so the maximum over the grid is
enough.

**Tail of the sum over R [proven].** Λ is a_0/2 times the integer triples n with even sum: volume 2 per point, covering radius 1. For
σ > 0 and r > 1

    sum_{|n| > r} e^{−σ|n|}  ≤  2π e^{−σ(r−2)} ((r−1)²/σ + 2(r−1)/σ² + 2/σ³).      (14)

*Proof.* For y in the Voronoi cell of n, |n| ≥ |y| − 1, and |y| > r − 1. So the sum is at most (1/2) ∫_{|y| > r−1} e^{−σ(|y|−1)} dy
= 2π e^σ ∫_{r−1}^∞ x² e^{−σx} dx. ∎

In (7) and (8) σ = η m a_0/2.

**The gap from the trial vectors [proven].** At a grid point let λ_1 ≤ λ_2 ≤ ... be the levels of H(k), l_j ≤ λ_j proven for j ≤ N,
λ_{N+1} ≥ mu + g proven, and u = Tr(H(k) P~). Then λ_N ≤ u − sum_{j<N} l_j, by the variational principle for the sum of the N lowest
levels. If the right side is ≤ mu − g, exactly N levels lie below mu and none in (mu − g, mu + g). So the checker needs no count from
above, unlike in 1D. For N = 1 this is λ_1 ≤ u.

**One k per orbit in (9) and (11) [proven].** Only the 12 symmetries of V and rho are used. The trial state at σk is the image of the one
at k. H(σk) is the image of H(k), so e, u and l are the same at both and (9) holds at each. The means < > are then sums over orbits with
their sizes as weights, and rho~ is the average of the densities over the symmetries. If σk = k + G' for some σ ≠ 1, the images of P~
differ, and we take their average: the bound on |Tr(w(P~ − P))| holds for each image, hence for the average.

**(3) as a count [proven].** (3) is the same as D_0² + W/(1 − a) ≥ −b/(1 − a). So the Schur complement of rhf-3d.md, step 3, for the
coefficients W_G/(1 − a) and the number −b/(1 − a) must have no negative eigenvalue. That step is about the full space.

## 4. Float test of the lemmas [tested]

`estimate3d.py lemmas`: 400 draws for each of the three 1D models and the three crystals of section 6. Random k, a, t and w (short and
long range, not self-adjoint), complex ζ at 80–99.9 % of the largest s, random perturbed projectors. There was no violation of "b from
k = 0 is enough", (4), the distance phi and the count of Lemma 1, the box, (9) or (10).

- |w|/c_w reached 0.76 in 1D and 0.39 in 3D.
- The true density error reached 12 % of (9) and 25 % of (10) in 1D, 1 % and 9 % in 3D. Random draws are not extremal, so for these two the
  test is weak.
- Our first run reported levels below −b(0) in five of the six models. The cause was the cutoff: b was not converged, and the plane waves
  at two k span different spaces. With b at Ecut 70 (3D) or 800 (1D) this is gone. The same error made b up to 0.1 Ry too small at Ecut 24
  for a = 0.95. So a checker must prove (3) in the full space, with the Schur complement, at a high cutoff.

## 5. What the new constants gain in 1D [estimate]

`estimate3d.py 1d`: the three models of the 1D note, with their self-consistent densities. "a, b" uses (3) for the energy and keeps the
old density part. "a, b, dual" also uses (8). The k-point columns give n for (k-grid + density) ≤ 1e-3 / 1e-6 / 1e-9 / 1e-12. The formulas
of the 1D note, run in this script, reproduce its table at n = 8, 16 and 32 up to one unit in the last digit.

| model | largest \|ζ\|: v → a, b | best a, b | v | 1D note | a, b | a, b, dual |
|---|---|---|---|---|---|---|
| insulator | 0.156 → 0.191 (×1.22) | 0.95, 0.91 | 1.81 | 10 / 17 / 24 / 31 | 10 / 14 / 19 / 25 | 8 / 14 / 19 / 25 |
| strong | 0.101 → 0.137 (×1.36) | 0.95, 0.42 | 1.33 | 18 / 26 / 36 / 47 | 18 / 24 / 30 / 35 | 13 / 18 / 26 / 34 |
| two-pairs | 0.122 → 0.127 (×1.03) | 0.95, 1.95 | 2.41 | 15 / 23 / 32 / 41 | 15 / 22 / 31 / 40 | 15 / 22 / 31 / 40 |

- (3) saves up to a quarter of the k-points, but almost nothing for *two-pairs*, where b is not much smaller than v.
- The dual density part helps *strong* most, the model with the large kappa. For *two-pairs* it is about as good as the old one.
- a was searched in steps of 0.05 up to 0.95. The best a sits at that edge in 1D, so a little more is available.

## 6. Estimates for 3D [estimate]

**The crystals.** All fcc with a_0 = 8 bohr. They are our choice:

- *rhf-3d*: the crystal of rhf-3d.md, N = 4.
- *wide*: the same with V doubled, N = 4.
- *ionic*: V = −1/2 Ry on all (±1, ±1, ±1), −3/10 Ry on all (±2, 0, 0), N = 1. One attractive centre and one pair per cell, with 48 symmetry
  operations instead of 12. **Chosen because it is easy:** the gap is about 19 times the width of the occupied band. It is not empty, since
  the true grid error at m = 2 is 1e-3 Ry, but it is close to a lattice of separate pairs.

Self-consistent on the 4×4×4 grid, levels from the 6×6×6 grid, Ecut 24, energies in Ry:

| | rhf-3d | wide | ionic |
|---|---|---|---|
| gap | 0.330 | 0.799 | 1.370 |
| occupied levels | −0.502 to 0.984 | −1.855 to −0.671 | −1.103 to −1.029 |
| v = sum\|W_G\| | 6.47 | 14.53 | 4.94 |
| best a, b | 0.85, 1.205 | 0.80, 3.189 | 0.85, 2.702 |
| largest \|ζ\| (bohr⁻¹) with v | 0.029 | 0.052 | 0.145 |
| largest \|ζ\| with a, b | 0.047 | 0.096 | 0.173 |
| limit of the method | 0.088 | 0.192 | 0.400 |
| true grid error of 2<f>, m = 4 against m = 6 | 1.0e-2 | 1.7e-3 | 1.1e-6 |

"Limit of the method" is the |y| at which Re S(H(k + iy) − mu) stops being positive, over sampled k and directions. It limits every bound
built on S = sgn(H − mu) with mu in the middle of the gap.

**Grid size for the k-grid part 4A_f alone**, as m (orbits of k-points under the symmetries of the crystal):

| 4A_f ≤ | constants | rhf-3d | wide | ionic |
|---|---|---|---|---|
| 1e-3 | v, as in 1D | 87 (56804) | 52 (12429) | 16 (145) |
| 1e-3 | a, b | 50 (11076) | 25 (1469) | 13 (84) |
| 1e-3 | limit of the method, infinitely fine gap mesh | 25 (1469) | 12 (189) | 5 (10) |
| 1e-4 | a, b | 58 (17140) | 29 (2255) | 15 (120) |
| 1e-6 | v, as in 1D | 127 (174784) | 74 (35188) | 24 (413) |
| 1e-6 | a, b | 75 (36594) | 38 (4960) | 20 (256) |

For 1e-3 the gain from (3) in orbits is a factor 5 for *rhf-3d*, 8 for *wide* and 1.7 for *ionic*. The 1D note's estimate "about m = 128 for
1e-6" is confirmed. Proving the gap on a much finer mesh than the quadrature would save only 1 to 3 in m on top.

**Width against the grid**, k-grid part / density part from B alone:

| m | rhf-3d | wide | ionic |
|---|---|---|---|
| 12 | no strip | 5.0 / 2.8e5 | 1.5e-3 / 6.8e-3 |
| 14 | no strip | 9.6e-1 / 8.2e3 | 1.7e-4 / 1.2e-4 |
| 16 | no strip | 2.3e-1 / 4.9e2 | 2.2e-5 / 2.5e-6 |
| 20 | above 40 | 1.8e-2 / 3.8 | 3.7e-7 / 1.0e-9 |
| 24 | 4.8 / 9.4e5 | 1.7e-3 / 4.1e-2 | 6.6e-9 / 4.7e-13 |
| 32 | 2.2e-1 / 1.6e3 | 1.7e-5 / 6.9e-6 | |
| 48 | 1.7e-3 / 1.4e-1 | 2.3e-9 / 2.7e-13 | |
| 64 | 1.8e-5 / 2.5e-5 | | |

**The trial vectors are not negligible.** alpha²/2 is a large multiple of e = u − l:

| alpha²/2 divided by e | rhf-3d | wide | ionic |
|---|---|---|---|
| from (9) | 330 | 204 | 72 |
| from (10) | 36 | 22 | 8.5 |
| from (10) with the true \|H − mu\|⁻¹ on the empty states | 3.9 | 2.6 | 1.7 |

So a width of 1e-3 needs the linear problem solved to a few 1e-5 or better, which means a higher Ecut and larger matrices.

**The whole cost for a width of at most 1e-3 Ry.** The linear part, |rho~ − rho|, time and size per k-point were measured with the unchanged
checker of `experiments/rhf3` on the 2×2×2 grid (trial vectors with 5 digits) and carried over to m. Each k-point counts one matrix, N + 2
inertia counts and the upper bound. m is the smallest grid that brings (11) below 1e-3; "none" means that the terms without the k-grid
already exceed it.

| crystal | Ecut | waves | linear part | one count | per k-point | alpha from | m | orbits | width | CPU-hours | MB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| rhf-3d | 32 | 188 | 2.3e-4 | 0.16 s | 1.3 s | (10) | none | | ≥ 6.7e-3 | | |
| rhf-3d | 40 | 273 | 3.7e-5 | 0.33 s | 3.0 s | (10) | 70 | 29856 | 9.9e-4 | 25 | 161 |
| rhf-3d | 50 | 367 | 3.6e-6 | 0.55 s | 4.9 s | (10) | 59 | 18010 | 8.8e-4 | 24 | 118 |
| wide | 50 | 367 | 2.2e-4 | 0.60 s | 5.2 s | (10) | none | | ≥ 3.6e-3 | | |
| wide | 60 | 491 | 1.8e-5 | 1.3 s | 11.8 s | (10) | 30 | 2496 | 6.6e-4 | 8.2 | 22 |
| wide | 70 | 604 | 2.5e-6 | 1.9 s | 16.6 s | (10) | 29 | 2255 | 5.2e-4 | 10 | 23 |
| ionic | 26 | 143 | < 1e-5 | 0.12 s | 0.6 s | (9) | 15 | 120 | 8.7e-4 | 0.02 | 0.12 |
| ionic | 32 | 188 | 2e-6 | 0.27 s | 1.5 s | (9) | 14 | 104 | 7.5e-4 | 0.04 | 0.11 |
| ionic | 40 | 273 | 6.7e-7 | 0.32 s | 1.8 s | (9) | 14 | 104 | 4.5e-4 | 0.05 | 0.14 |

For *ionic*, 1e-5 Ry would take m = 18, 195 orbits, 0.13 CPU-hours and 0.3 MB at Ecut 50 with (9).

The times are CPU seconds on a shared machine and varied by up to a factor 2 between runs. Not counted: rounding, c_w, the count for (3), and
assembling (10).

## 7. Verdict [estimate]

The bar was a proven width of 1e-3 Ry for less than about 2 CPU-hours and 5 MB.

- **No-go for *rhf-3d*, the crystal we have certified so far.** About 24 CPU-hours and 120 MB, from some 18000 k-points. The cause is the
  gap, 0.33 Ry with occupied levels spread over 1.5 Ry. Better constants would not be enough: at the limit of the method the k-grid part
  alone still takes about 1500 orbits, so 2 CPU-hours and 10 MB.
- **No-go for *wide* with these constants.** About 8 CPU-hours and 22 MB. Here the limit of the method, 189 orbits, would meet the bar, so
  sharper lemmas could change the answer. We do not have them.
- **Go for *ionic*.** About 0.05 CPU-hours and 0.15 MB, and without (10). With only the 12 symmetries of the present checker there are
  288 orbits instead of 104, still under 0.2 CPU-hours and 0.5 MB.

So a complete energy enclosure for an infinite 3D crystal looks affordable, but only for one with a wide gap and a narrow band. For
*ionic* we then did it (section 8).

**Least certain:**

1. Sections 1 to 3 and the checker have each had only one second reader, from the team, and no outside review.
2. The linear part comes from the 2×2×2 grid and is assumed equal on finer ones. For the two no-go crystals it decides Ecut.
3. g comes from the 6×6×6 grid. The gap over a finer grid can only be smaller. *ionic* has room for this, the others do not.
4. In the estimates of section 6 (not in section 8), c_P is computed with 0 < |G|² ≤ 20 and Ecut 40, and c_w with four short G and three k. Both can be slightly low.

## 8. The certificate for *ionic* [proven by the checker]

[`experiments/rhf3k`](../experiments/rhf3k/) contains the checker, the producer and the certificate. **The crystal was chosen because it is
easy** (gap about 19 times the band width, one pair per cell). It is a model crystal, not a material. The energy is that of reduced
Hartree–Fock, without exchange or correlation, for states with the period of the lattice, and the numbers of the model are read as exact.

    −2.975086250 ≤ E_inf ≤ −2.974577322 Ry per cell

It uses the 14×14×14 grid, Ecut 40 and the 12 symmetries of rhf-3d.md. Every step of sections 1 to 3 that it needs is checked, with (9)
for alpha.

| | certificate | estimate in section 6 |
|---|---|---|
| width | 5.09e-4 | 4.5e-4 |
| k-grid part | 1.78e-4 | 1.7e-4 |
| density part | 3.31e-4 | about 2.8e-4 |
| linear problem | 8.4e-7 | 6.7e-7 |
| orbits | 288 (12 symmetries) | 104 (48 symmetries) |
| CPU time of the check | 0.18 h | under 0.2 h with 288 orbits |
| size | 0.38 MB | under 0.5 MB with 288 orbits |

The width and its parts are rounded up separately, also in the table below: there the density part has two digits, so 3.31e-4 here and 3.4e-4 there are the same number. The check took 9.5 minutes with 2 processes on a machine that was busy with other work.

**Width against m and Ecut.** Only the row in bold is certified and verified. The others were computed by the producer with the checker's
own bounds, but no certificate was written.

| m | Ecut | orbits | width | k-grid | density | linear problem |
|---|---|---|---|---|---|---|
| 12 | 32 | 189 | 1.20e-2 | 1.5e-3 | 1.1e-2 | 3.0e-6 |
| 14 | 26 | 288 | 1.63e-3 | 1.8e-4 | 1.4e-3 | 6.3e-6 |
| 14 | 32 | 288 | 8.5e-4 | 1.8e-4 | 6.7e-4 | 2.9e-6 |
| **14** | **40** | **288** | **5.09e-4** | **1.8e-4** | **3.4e-4** | **8.4e-7** |
| 16 | 32 | 417 | 2.7e-4 | 2.2e-5 | 2.5e-4 | 3.0e-6 |

The density part has two sources: the grid, through B, which falls fast with m, and the trial vectors, through alpha, which falls only
with Ecut. At m = 14 a higher Ecut halves it. At m = 16 almost all of it comes from the trial vectors. At Ecut 26 the width is 1.6e-3
for m = 14, so that grid is not enough there, as the estimate said.

**Independent energies [tested].** `compare.py` is a separate float program: its own SCF on each grid, no symmetry but k ~ −k, nothing
imported from the checker or the producer. "Residual" is the largest change of a coefficient of V_rho in the last SCF step.

| k-grid | Ecut | energy, Ry per cell | residual, Ry |
|---|---|---|---|
| 10³ | 26 | −2.974985754 | 3.3e-11 |
| 12³ | 26 | −2.974985749 | 3.3e-11 |
| 16³ | 26 | −2.974985761 | 3.3e-11 |
| 10³, shifted by half a step | 26 | −2.974985803 | 3.3e-11 |
| 10³ | 36 | −2.974991944 | 3.7e-11 |

All lie in the enclosure, 9.4e-5 or more above its lower end and 4.0e-4 or more below its upper end. The basis error is 6e-6 between the two
cutoffs. The grids differ by up to 5e-8, more than the residual. We think this is the cutoff: the set of plane waves with |k+G|² ≤ Ecut
changes with k, so the energy has small jumps in k. In line with that, the spread over the grids 6³, 8³, 10³ and the shifted 6³ falls
from 2.3e-7 at Ecut 26 to 4.9e-8 at Ecut 36.

The true k-grid error at m = 14 is therefore far below the 1.8e-4 we prove. The enclosure is wide because the proof is, not because the
energy is uncertain by that much.

## 9. What we read

**A certified full-zone energy in 3D, k-grid error included: none found in what we read.** For this note that is one paper; we did no new
literature search.

Gontier and Lahbabi (2016), [arXiv 1507.00316v2](https://arxiv.org/abs/1507.00316): the statements of section 3, and section 5 up to 5.4.
Section 4 and the rest were only searched for keywords, so how they treat the self-consistent density there is not covered here. For the
linear problem, their Lemma 5.7 bounds the density by testing it against a function W in L¹, with a Hilbert–Schmidt (Kato–Seiler–Simon)
inequality and an explicit constant built from sum_K 1/(1+|K|²)². This gives the sup norm of the density error, with no sum over 1/|G|² and
no Sobolev constant. **Our (4) is the same mechanism in the dual of the Coulomb norm**, so the idea is not ours. We did not see (3) or an
estimate of the cost in the parts we read.

In this repository we read rhf-kgrid-1d.md and rhf-3d.md, and the checkers and producers of `experiments/rhf1k` and `experiments/rhf3`.
