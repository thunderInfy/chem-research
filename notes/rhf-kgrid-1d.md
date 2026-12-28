# Removing the k-grid error in 1D: a certified energy per cell of the infinite crystal

2026-12-28. Continues [rhf-1d.md](rhf-1d.md), which certifies the energy on a fixed k-grid.

**Answer.** For a 1D reduced Hartree–Fock (rHF) crystal with a gap, the integral over the Brillouin zone can be enclosed from
finitely many k-points. One inequality per grid point proves two things together: the gap at every k, and a strip of
analyticity around the real axis. The grid average then differs from the integral by at most an explicit, exponentially small
number.

Labels: **[proven]** on paper here or by a checked certificate, **[tested]** numerically, **[conjectured]** neither.

## 1. The full-zone problem

Cell [0, 2π), so G is an integer and k has period 1. N electron pairs per cell, spin factor 2, V(x) = 2 sum_{G>0} V_G cos Gx
with finitely many real V_G, V_0 = 0, kappa ≥ 0. All as in rhf-1d.md, section 1, with the grid average replaced by an integral.

A **state** is a measurable map k ↦ gamma_k on [0, 1) into operators on L²(cell) with 0 ≤ gamma_k ≤ 1, ∫ Tr gamma_k dk = N and
finite kinetic energy ∫ Tr[(p+k)² gamma_k] dk, p = −i d/dx. These are the density matrices on L²(R) that commute with
translations by one cell. As before only the total trace is fixed. With rho_G = 2 ∫ Tr(e^{−iGx} gamma_k) dk,

    E(gamma) = 2 ∫ Tr[((p+k)² + V) gamma_k] dk + ½ D(rho_gamma, rho_gamma),
    D(f, g) = kappa sum_{G≠0} conj(f_G) g_G / G²,

and **E_inf** is the infimum of E, per cell. That this is the limit of large finite systems is known for rHF (Catto, Le Bris and
Lions (2001); Cancès, Deleurence and Lewin (2008); both seen only through Gontier and Lahbabi (2016)). We do not use it: E_inf is
defined by this formula. States that break the translation symmetry are not in the class.

For a real even trial density rho with finitely many coefficients, let W = V + V_rho, with coefficients
W_G = V_G + kappa rho_G/G², W_0 = 0, and

    H(k) = (p+k)² + W,    v = sum_{G≠0} |W_G| ≥ sup|W|.

H(k+1) and H(−k) are unitarily equivalent to H(k): shift G by one, reflect x.

**Identity [proven].** For every state,

    E(gamma) = 2 ∫ Tr(H(k) gamma_k) dk − ½ D(rho, rho) + ½ D(rho_gamma − rho, rho_gamma − rho).      (1)

*Proof.* |rho_{gamma,G}| ≤ 2N, so D(rho_gamma, rho_gamma) is finite, and W is a finite trigonometric sum, so every term is
finite. 2 ∫ Tr(V_rho gamma_k) dk = D(rho, rho_gamma). Expand the last square. ∎

Suppose that for every real k exactly N levels of H(k) lie below one number mu and none equals mu. Let P(k) project on these N
levels and f(k) = Tr(H(k)P(k)), their sum. Then for every state

    ∫ Tr(H gamma_k) dk − mu N = ∫ Tr((H − mu) gamma_k) dk ≥ ∫ (f(k) − mu N) dk,

with equality for gamma = P. By (1), with gamma = P for the upper bound,

    2 ∫ f dk − ½ D(rho, rho)  ≤  E_inf  ≤  2 ∫ f dk − ½ D(rho, rho) + ½ |rho_P − rho|²,    |x|² = D(x, x).      (2)

**[proven]** So the formulas of the sketch we started from are right, and what is left is ∫ f dk and a bound on rho_P. The trial
state P(k) exists at every k; nobody has to write it down.

## 2. Which route

- **(A) Exponential convergence.** With a gap for all k, f is analytic in a strip and the grid average converges exponentially.
  This needs a proven strip, a proven bound on f in it, and the gap at every k.
- **(B) Intervals.** Bound the levels between grid points from data at the grid points. The bound in
  [dft-scoping.md](dft-scoping.md), section 1, loses O(h) in the interval length h; using derivatives at the centre would make it
  O(h²). A width of 1e-9 would then take 1e4 points or more in 1D **[conjectured]**, against tens for (A). Its lower bound
  needs no gap.

We take **(A), with the gap and the strip proven in the spirit of (B)**. The reason: the perturbation bound that carries a gap
from a grid point to a real neighbour carries it, unchanged, to a complex neighbour. So the step that proves the gap for all k
also gives the strip. For a metal this fails, and only the lower bound of (B) would be left. We do not pursue that here.

"A gap at the grid points is not enough" is right as stated. A gap at the grid points **that is large against the spacing**, in
the sense of (4) below, is enough.

## 3. From grid points to a strip

Write D_k = p + k, so D_k² = H(k) − W ≤ H(k) + v, and for complex ζ: H(k+ζ) = H(k) + 2ζ D_k + ζ².

**Lemma 1 (gap in a disc) [proven].** At a real k_0 let exactly N levels of H(k_0) lie below mu and none in (mu − g, mu + g),
g > 0. Let C be a bounded operator, not necessarily self-adjoint, with ‖C‖ ≤ r, and ζ complex with

    phi(|ζ|, r) = g − |ζ|² − 2|ζ| sqrt(g + mu + v) − r > 0.      (3)

Then H(k_0+ζ) + C has no spectrum on the line Re z = mu, and exactly N eigenvalues, counted with algebraic multiplicity, to the
left of it.

*Proof.* Let S = sgn(H(k_0) − mu), which is self-adjoint and unitary and commutes with H(k_0). Take u in the domain, |u| = 1,
and X = <u, |H(k_0) − mu| u> ≥ g. Then |D u|² ≤ <u, (H(k_0) + v) u> ≤ X + mu + v. For z = mu + is,

    Re <Su, (H(k_0+ζ) + C − z) u>  ≥  X − |ζ|² − 2|ζ| sqrt(X + mu + v) − r,

because <Su, u> is real, so the term with is drops out. The right side increases with X as long as |ζ|² < X + mu + v. Here
mu + v > 0, since H(k_0) ≥ −v has a level below mu, and (3) gives |ζ|² < g. So the right side is at least phi > 0, and
|(H(k_0+ζ) + C − z)u| ≥ phi. The operator is H(k_0) plus a relatively compact perturbation, so it has compact resolvent and index
zero, and injective with a lower bound means invertible. For the count, replace (ζ, C) by (tζ, tC), 0 ≤ t ≤ 1. (3) holds along
the way, by Lemma 2 the eigenvalues left of the line stay in a fixed box, and their number, the rank of a contour integral that
is continuous in t, stays N. ∎

**Lemma 2 (a box for the eigenvalues) [proven].** Let k, y be real, |y| ≤ η, ‖C‖ ≤ r, and let e be an eigenvalue of
H(k+iy) + C with Re e ≤ mu. With T = mu + v + η² + r,

    −v − η² − r ≤ Re e ≤ mu,    |Im e| ≤ 2η sqrt(T) + r.

*Proof.* Let u be a unit eigenvector. H(k+iy) = H(k) + 2iy D_k − y². The real part of e = <u, (H(k+iy)+C)u> is
<H(k)> − y² + Re<C>, so <H(k)> ≤ mu + η² + r and <D_k²> ≤ <H(k)> + v ≤ T. The lower bound is H(k) ≥ −v. The imaginary part is
2y<D_k> + Im<C>, and |<D_k>| ≤ sqrt(T). ∎

This bounds f in the strip without bounding P, which is not an orthogonal projector for complex k.

**The strip [proven].** Take the grid k_i = i/n, i = 0 … n−1, and h = 1/(2n). Every z with |Im z| ≤ η is within
sqrt(h² + η²) of a grid point, up to a whole period. So if the hypothesis of Lemma 1 holds at every k_i, with one mu and one g,
and

    phi( sqrt(h² + η²), r ) > 0,      (4)

then for all z in the strip and all ‖C‖ ≤ r exactly N eigenvalues of H(z) + C lie left of Re = mu, and none on it. On the real
axis with C = 0 this is the gap at every k that (2) needs. The largest |ζ| allowed is
sqrt(2g + mu + v − r) − sqrt(g + mu + v), for r = 0 about g / (2 sqrt(g + mu + v)) when g is small.

**Aliasing of the energy [proven].** Let f_C(z) be the sum of these N eigenvalues for C = c e^{−iGx}, |c| ≤ r. It is Tr((H+C)P)
with P a Riesz projector, so it is analytic, and since C commutes with the shift of G it has period 1. By Lemma 2 all N
eigenvalues lie in a rectangle with some centre c_0 and half-diagonal

    R(η, r) = sqrt( (T/2)² + (2η sqrt(T) + r)² ),      T = mu + v + η² + r.

So |f_C − N c_0| ≤ N R in the strip, and the Fourier coefficients of f_C with m ≠ 0 are at most N R e^{−2πη|m|}. The grid
average minus the integral is the sum of those with m a nonzero multiple of n (the standard argument for the trapezoidal rule),
hence

    | (1/n) sum_i f_C(k_i) − ∫ f_C dk | ≤ A(η, r) := 2 N R(η, r) / (e^{2πηn} − 1).      (5)

**Aliasing of the density [proven].** Let h_G(k) = Tr(e^{−iGx} P(k)). It is the derivative of f_C at c = 0. The left side of
(5), without the modulus, is analytic in c for |c| < r and bounded by A(η, r), so by Cauchy its derivative at 0 is at most
A(η, r)/r. For all G ≠ 0

    | (1/n) sum_i h_G(k_i) − ∫ h_G dk | ≤ B := A(η', r)/r,      (6)

where (η', r) is any second pair satisfying (4) with r > 0. The energy uses its own η with r = 0.

## 4. The enclosure

At each k_i the certificate gives lower bounds on the N lowest levels, with sum l_i, and N rational trial vectors. Their
projector P~_i is an exact rational matrix. Let u_i = Tr(H(k_i) P~_i) ≥ f(k_i), rho~_G = (2/n) sum_i Tr(e^{−iGx} P~_i), and let
< > be the grid average.

**Lower bound [proven].**

    E_inf ≥ 2<l> − 2A(η, 0) − ½ D(rho, rho).

**Upper bound [proven].**

    E_inf ≤ 2<u> + 2A(η, 0) − ½ D(rho, rho) + ½ ( |rho~ − rho| + sqrt(kappa π²/3) (α + 2B) )²,
    α = 2 < sqrt(2N (u_i − l_i)/g) >.

*Proof.* Put (5) in (2). For rho_P: Q_i = P~_i − P(k_i) is a difference of two rank-N projectors, and P(k_i) is a spectral
projector, so u_i − f(k_i) = Tr((H−mu)Q_i) = Tr(|H−mu| Q_i²) ≥ g |Q_i|²_HS. Q_i has rank at most 2N, so its trace norm is at most
sqrt(2N (u_i − l_i)/g). With (6), every coefficient of rho_P − rho~ is at most α + 2B, and
|x|² ≤ kappa sup|x_G|² sum_{G≠0} 1/G² = kappa (π²/3) sup|x_G|². ∎

The last term is quadratic in all of its parts, so crude constants in α and B do little harm.

**Width [proven].** E_high − E_low = 4A(η, 0) (k-grid) + ½(…)² (density; it contains B) + 2<u − l> (linear problem), up to
rounding.

**What the checker must verify.** (i) H_PP(k_i) − (mu − g) has at least N negative eigenvalues, so lambda_N(k_i) < mu − g.
(ii) The reduced matrix of dft-scoping.md at mu + g has at most N negative eigenvalues, so lambda_{N+1}(k_i) ≥ mu + g in the full
space. (iii) The lower level bounds, by the same count. (iv) Condition (4) for (η, 0) and (η', r). (v) The arithmetic above. By
symmetry only 0 ≤ k_i ≤ ½ is needed.

**Without a gap** (i) and (ii) cannot both hold near the k where two levels touch, so there is no verdict. For V = 0 that is
k = ½ for odd N and k = 0 for even N.

**Float test of the lemmas [tested].** For the two self-consistent densities of rhf-1d.md we drew 3000 random (k, ζ, C) each,
with C not self-adjoint. No draw violated the count or the distance phi of Lemma 1, or the box of Lemma 2.

## 5. Results

Not yet run.

## 6. Prior art

Exponential convergence for insulators is not ours. What we needed is a version in which every hypothesis is checked by the
machine and every constant is a number. A complete energy enclosure for the infinite crystal, with k-grid, basis,
self-consistency and rounding included: **none found in what we read**. The search was short.

| source | read | what it gives |
|---|---|---|
| Gontier and Lahbabi (2016), [arXiv 1507.00316v2](https://arxiv.org/abs/1507.00316) | sections 1–4 and 6; section 5 up to Lemma 5.5; part of 7; the rest searched for keywords | **The closest.** rHF, 3D, insulators: energy, density and mean-field Hamiltonian on an L-point grid converge exponentially. Same mechanism: strip plus Riemann sums. For the *linear* problem all constants are explicit in terms of the lattice, sup\|V\|, the Fermi level and the gap, and called "very crude". For the *self-consistent* problem the constants are only said not to depend on L, and the estimate starts at an unspecified L. The gap is a hypothesis; basis and rounding errors are not treated. |
| Cancès et al. (2020), [arXiv 1805.07144v2](https://arxiv.org/abs/1805.07144) | abstract, start of the introduction, parts of section 2, start of 5.3 with Lemma 5.8, conclusion; theorem statements by search; not every proof | "We focus on the metallic case": rates for interpolation and smearing. V is given, "non self-consistent", so not rHF. The constants exist but are not computed. Eigenvalues on the grid are taken as exact (Remark 2.2). Self-consistency and the plane-wave basis are left open in the conclusion. |
| Hoang, Plum and Wieners (2009), [doi 10.1007/s00033-008-8021-2](https://doi.org/10.1007/s00033-008-8021-2) | abstract; also most of a slide set by Plum (SCAN 2008) on the 3D case | Computer-assisted proof of photonic band gaps: verified eigenvalues on a finite k-grid, then all real k by perturbation. Lemma 1 with real ζ is this idea. It proves gaps, not integrals over the zone. |
| "Automatic, high-order, and adaptive algorithms for Brillouin zone integration", [arXiv 2211.12959](https://arxiv.org/abs/2211.12959) | search excerpt only | Quotes the standard error bound of the trapezoidal rule in a strip, our (5). |
| Herbst et al. (2020), [arXiv 2004.13549](https://arxiv.org/abs/2004.13549) | search excerpt only | Guaranteed band-structure bounds; names Brillouin zone sampling and self-consistency as neglected errors. |

**Our constants against the explicit ones [conjectured: our own rough translation to 1D].** The strip of Gontier and Lahbabi
(2016), Lemma 5.2, would be about 0.014 wide for our *insulator*. Lemma 1 gives about 0.156. So their constants would do the same
job with about ten times as many k-points.
