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

**The constant in (4) cannot be improved much [proven].** Take V = 0, N = 1 and n odd. The levels touch at k = ½, which is not a grid
point. At the grid points the gap is 1/n, so g = 1/(2n) with mu = ¼ + 1/(4n²), and v = 0. Then phi(h, 0) is about −3/(4n²): (4) fails, as
it must, but only by a relative O(1/n). With 2(1 − ε)|ζ| in place of 2|ζ| it would hold for large n and "prove" a gap that is not
there. The tests contain this case.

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

**Enclosures [proven]**, by the proof above and a checked certificate in [`experiments/rhf1k`](../experiments/rhf1k/). Units: ħ²/2m = 1,
cell 2π. *insulator* (V_1 = −1, V_2 = 1/5, kappa = 1/4) and *strong* (V_1 = −10, V_2 = 1/5, kappa = 10) are the two gapped models of
rhf-1d.md. *two-pairs* (V_1 = −1/2, V_2 = −1, kappa = 1/2, N = 2) is new here.

| certificate | k-points | E_low | E_high | width | k-grid | density | linear problem |
|---|---|---|---|---|---|---|---|
| `insulator-8` | 8 | −1.45810 | −1.44401 | 1.5e-2 | 6.0e-3 | 8.2e-3 | 1.3e-19 |
| `insulator-24` | 24 | −1.4551041461118 | −1.4551041455086 | 6.1e-10 | 6.1e-10 | 6.3e-16 | 1.9e-19 |
| `insulator-64` | 64 | −1.4551041458102253143420 | −1.4551041458102253136173 | 7.3e-19 | 5.1e-27 | 5.2e-19 | 2.1e-19 |
| `strong-32` | 32 | −9.61104038092 | −9.61104036829 | 1.3e-8 | 1.3e-8 | 2.6e-11 | 5.4e-24 |
| `strong-64` | 64 | −9.61104037461350528368 | −9.61104037461350526602 | 1.8e-17 | 1.8e-17 | 1.1e-21 | 5.7e-24 |
| `two-pairs-32` | 32 | −0.8338873575497 | −0.8338873568045 | 7.5e-10 | 7.5e-10 | 8.2e-15 | 1.8e-16 |
| `two-pairs-64` | 64 | −0.833887357177134177 | −0.833887357177131777 | 2.4e-15 | 1.5e-20 | 2.3e-15 | 1.8e-16 |

All seven are checked in about 4 s. The width and its three parts are rounded up separately.

**The k-grid error of the rhf1 certificates [proven].** On their own grid of 4 points they have a width below 1e-16. Against the full zone:

| model | 4 k-points (rhf1) | full zone | error of the grid |
|---|---|---|---|
| insulator | −1.4551039743573 | −1.4551041458102 | +1.71e-7 |
| strong | −9.6110078522292 | −9.6110403746135 | +3.25e-5 |

So the grid error was larger than the certified width by twelve orders of magnitude or more. The rhf1 certificates are still correct: they are
about the model with the grid.

**Width against the number of k-points.** `make.py --table`; the bounds come from the checker's own function, the certificates are not
kept. Each entry is the width, and in brackets k-grid / density. The linear problem is left out where it is below both.

| n | insulator | strong | two-pairs |
|---|---|---|---|
| 4 | 1.4e2 (7.9e-1 / 1.4e2) | no strip | no strip |
| 6 | 5.3e-1 (5.4e-2 / 4.7e-1) | 2.2e4 (8.0e-1 / 2.2e4) | 3.1e2 (1.0 / 3.1e2) |
| 8 | 1.5e-2 (6.0e-3 / 8.2e-3) | 2.6e2 (1.2e-1 / 2.6e2) | 7.1 (1.5e-1 / 7.0) |
| 12 | 9.9e-5 (9.5e-5 / 4.0e-6) | 1.0 (6.1e-3 / 1.0) | 1.9e-2 (5.0e-3 / 1.4e-2) |
| 16 | 1.7e-6 (1.7e-6 / 2.2e-9) | 7.7e-3 (4.1e-4 / 7.3e-3) | 2.4e-4 (2.0e-4 / 3.8e-5) |
| 24 | 6.1e-10 (6.1e-10 / 6.3e-16) | 2.6e-6 (2.2e-6 / 4.3e-7) | 3.7e-7 (3.7e-7 / 2.8e-10) |
| 32 | 2.3e-13 (2.3e-13 / 5.0e-19) | 1.3e-8 (1.3e-8 / 2.6e-11) | 7.5e-10 (7.5e-10 / 8.2e-15) |
| 48 | 7.4e-19 (3.3e-20 / 5.1e-19), linear 2.0e-19 | 4.6e-13 (4.6e-13 / 9.4e-20) | 5.6e-15 (3.2e-15 / 2.2e-15), linear 1.8e-16 |
| 64 | 7.3e-19 (5.1e-27 / 5.2e-19), linear 2.1e-19 | 1.8e-17 (1.8e-17 / 1.1e-21) | 2.4e-15 (1.5e-20 / 2.3e-15), linear 1.8e-16 |

- *Few points:* the density part dominates. It is the aliasing bound B, squared.
- *More points:* the k-grid part dominates and falls like e^{−2πηn}, with η growing towards its limit as h shrinks.
- *Enough points:* what is left does not depend on n. It is the plane-wave cutoff in the level bounds: directly in the linear part, and through α in
  the density part. A larger Ecut would lower it.
- *The bound is far from the true grid error.* For *strong* at n = 8 the true error is about 8e-9 **[tested]**, and the k-grid part is 0.12.

**Independent check [tested].** `compare.py` runs the finite-difference solver of rhf1, which shares no code with the search or the checker, on finer
and finer grids.

| k-points, shift, x-points | insulator | strong | two-pairs |
|---|---|---|---|
| 4, 0, 64 | −1.4551039743907 | −9.6110078522027 | −0.8338438241718 |
| 8, 0, 64 | −1.4551041458434 | −9.6110403663501 | −0.8338873521506 |
| 16, 0, 64 | −1.4551041458436 | −9.6110403745870 | −0.8338873603579 |
| 16, 1/50, 64 | −1.4551041458436 | −9.6110403745870 | −0.8338873603579 |
| 12, 0, 128 | −1.4551041458100 | −9.6110403746098 | −0.8338873571868 |
| distance of the last row to the 64-point certificate | +2e-13 | +4e-12 | −1e-11 |

The k-sums have converged at 16 points: the shifted grid gives the same digits. What remains is the stencil, which 128 points reduce. The last row lies inside
`insulator-24`, `strong-32` and `two-pairs-32`. It misses the 64-point intervals by the distances shown, which is the accuracy of the
float calculation. So this supports the enclosures to about 1e-11 and cannot test the narrow ones further. The 4-point row shows the grid
errors of the table above.

**What this would cost in 3D [conjectured: a rough float estimate, nothing certified].** Lemmas 1 and 2 use only |ζ| and |D_k u|, so they hold for a complex
vector ζ, and the aliasing sum runs over lattice vectors. One step does not carry over: the bound |x|² ≤ kappa sup|x_G|² sum 1/G² uses a sum
that diverges in 3D, so the density part needs a bound on x_G that decays with G. We have not worked that out. For the energy part alone
take the crystal of [rhf-3d.md](rhf-3d.md): gap 0.33 Ry on the 4×4×4 grid, v about 6.5 Ry. Then |ζ| may be at most about 0.029 bohr⁻¹, and the distance to the nearest
grid point is up to 0.88/m bohr⁻¹ on an m×m×m grid. So nothing can be proven below about m = 30, and a k-grid part of 1e-6 Ry needs about
m = 128: 2 million k-points, some 2e5 orbits, at 9 CPU-seconds each about 18 CPU-days, or a few times that at the higher cutoff. That is
possible on a cluster but wasteful: the true grid error should be far smaller than the bound, as in 1D. The first thing to improve is v, the sum of
all |W_G|. It enters Lemma 1 only as a bound on the kinetic energy of states near mu.
Both points are taken up in [rhf-kgrid-3d.md](rhf-kgrid-3d.md).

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
