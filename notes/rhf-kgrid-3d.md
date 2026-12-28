# The k-grid error in 3D: a proof with usable constants, and what it would cost

2026-12-28. Extends [rhf-kgrid-1d.md](rhf-kgrid-1d.md) ("the 1D note") to the crystals of [rhf-3d.md](rhf-3d.md). No checker and no
certificate here.

Labels: **[proven]** on paper here, **[tested]** in floats on random draws, **[estimate]** float numbers that nothing certifies,
**[conjectured]** neither. The float script is [`estimate3d.py`](../experiments/rhf1k/estimate3d.py). No proof below has been checked
by a second reader.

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

By Cauchy–Schwarz L_k(G) ≤ L_k(0), so only finitely many G can attain the supremum, and c_w is computable with an explicit tail. A
checker needs it at the grid points only; the supremum over all k is used just for finiteness in (2). For a_0 = 8 bohr **[estimate]**:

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

**What a checker needs:** the counts of the 1D note at every grid point, one count for (3) for each a in use, c_w with its tail, and the
arithmetic of (5)–(11).

**No step fails.** The price is a gap that must be large against the grid spacing, as in 1D.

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
