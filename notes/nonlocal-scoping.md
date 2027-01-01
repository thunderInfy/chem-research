# Nonlocal pseudopotentials: the bounds survive, fcc argon is not affordable

*What came later (1 January 2027):* this note is about the k-grid and the strip, and its no-go holds for that route. Another route, without either, has since given a proven interval for the same model of argon in 1.78 CPU h ([T11](theorems.md#11-fcc-argon-by-the-gap-route), [gap route](gap-route-general.md)). The text below is as it was before.

**No-go for fcc argon.** The central estimate is **156 CPU h** (low 63, high 367) for a width of 1e-3 Ry per cell. The limit, fixed in
[`PLAN.md`](../experiments/rhfnonlocal/PLAN.md) before any cost number, was 20.

- **The bounds survive** separable nonlocal projectors, with one extra term in the strip and one step replaced: the diamagnetic inequality, which took (3)' from k = 0 to every
  k, fails for argon.
- **The projectors are cheap: a factor 1.03**, if the kinetic and the nonlocal part of the step in k are bounded together. That needs one norm that we have only sampled, not
  proven. Bounded one by one the factor is 2.7. Proving (3)' without the diamagnetic step costs another 1.3.
- **The gap is what costs: a factor of 16.** With helium's gap and everything else as in argon, the estimate is 10 CPU h.

Nothing here is a certificate. [proven] has a complete proof below, [tested] is a float comparison, [estimate] a float number or a formula with named assumptions, [open] is open.
Primes mark equations of [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md), plain numbers those of [`rhf-local-psp.md`](rhf-local-psp.md), (6N) to (8N) those of
[`rhf-block-kpoint.md`](rhf-block-kpoint.md). Ry and bohr, reduced Hartree-Fock (rHF: no exchange or correlation), V_0 = 0.

## The operator

H(k) = D² + W + V_nl(k) with D = k + G and V_nl(k) = β(k) h β(k)ᵀ. The columns of β(k) are the projectors at q = k + G, real for real k: an entire function of q·q times 1
(s channel) or q (p channel). h is a fixed real symmetric matrix. Argon has two s projectors and one p, so p = 5 columns with the m's counted. Its h is **positive definite with the
off-diagonal element** (det 52.7 for s). Factors (−i)^l cancel in the product. For an atom at τ a fixed unitary diag exp(iG·τ) on both sides remains, the same for all ζ, and it changes no norm.

**Continuation.** V_nl(k+ζ) = β(k+ζ) h β(k+ζ)ᵀ with a transpose and *no conjugation* is entire in ζ ∈ C³. Conjugating one factor is wrong for complex ζ, and a test rejects it. The growth
exp(r_l² η²/2) is below 1.0001 at the η that matters here, about 0.03.

## What survives

| step | what it used | verdict |
|---|---|---|
| (2) sandwich in the density | convexity, the sum of the N lowest levels | **survives**: Tr γV_nl is linear in γ |
| energy: grid mean of the sum of levels | H(k+G) unitarily equivalent to H(k), analytic in the strip | **survives**: both hold with V_nl. That the potential is independent of k is not used elsewhere |
| (3)' at k = 0 | W bounded | **survives**, extra term: the norm of the projectors' cut tail |
| (3)' from k = 0 to all k | diamagnetic inequality | **fails**, see below; replaced by a coarse mesh of k |
| (4)' c_w | only D² and w | unchanged |
| (5)' Lemma 1, the strip | H(k+ζ) − H(k) = 2ζ·D + ζ·ζ | **survives, extra term** s d(Y+u) |
| (6)' Lemma 2, the box | the same | **survives, extra term** |
| (7)', (8)' aliasing, density | Lemmas 1 and 2 | unchanged |
| (9)', (10)' trial vectors | (3)' at the grid point, gap | unchanged |
| Coulomb estimates, (11)' to (14)' | the density, W cut in G | unchanged. The projectors need their own cut tail |
| (6N) sum of levels | residual with finitely many entries | **survives**: V_nl X enters the residual, cut tail as a norm |
| (7N) | min-max | unchanged |
| (8N) count | row norm of W between near and far waves | **survives, extra term** below |

**A lemma less.** The proofs in `rhf-kgrid-3d.md` use (3)' only at the grid points k₀: both lemmas take D at k₀. So (3)' is needed at finitely many k.

## 1. The strip: the extra term

Write E(ζ) = V_nl(k₀+ζ) − V_nl(k₀) and T_u = D² + u, D at k₀. There are two ways to bound the step, with s = |ζ|:

    separate:  ‖T_u^{−1/2} E(ζ) T_u^{−1/2}‖ ≤ s d            joint:  ‖T_u^{−1/2} (2ζ·D + E(ζ)) T_u^{−1/2}‖ ≤ s d.      (A)

**Lemma 1 with projectors [proven, given (A)].** With Y_g = (g + M)/a, M = mu + b > 0 as in (5)', H(k₀+ζ) + C has no spectrum on Re z = mu and exactly N levels to the left if

    separate:  phi = g − s² − 2s√Y_g − s d (Y_g + u) − rel (Y_g + t) > 0
    joint:     phi = g − s² − s d (Y_g + u) − rel (Y_g + t) > 0.      (B)

*Proof.* Take S = sgn(H(k₀) − mu), a unit vector v, X = ⟨v, |H(k₀) − mu| v⟩ ≥ g and Y = (X + M)/a. As in (5)', |Dv|² ≤ Y and |DSv|² ≤ Y, by (3)' for the full H(k₀). So
|⟨Sv, Ev⟩| ≤ s d |T_u^{1/2} Sv| |T_u^{1/2} v| ≤ s d (Y + u); the joint form is the same with 2ζ·D + E. Hence Re⟨Sv, (H(k₀+ζ) + C − z)v⟩ is at least the left side of (B) with X, Y
in place of g, Y_g. With X = aY − M this is a quadratic in y = √Y, coefficient a − rel − s d of y², no positive term of first order, and a negative constant. If it is positive at √Y_g, its leading coefficient is
positive, it has one positive root, below √Y_g, and it increases from there on. So it is at least phi > 0 for all X ≥ g. The index and the count follow as in (5)' along
(τζ, τC), 0 ≤ τ ≤ 1: (B) holds for smaller s, and (A) by the next statement. ∎

**The slope at |ζ| = s covers all shorter steps [proven].** For a fixed vector z, F(x) = T_u^{−1/2}(2xz·D + E(xz))T_u^{−1/2}/x is analytic in the complex number x, also at 0, since E(0) = 0. So its norm is
subharmonic and its maximum over |x| ≤ s lies on |x| = s. All ζ of length s, complex ones included, contain that circle. ∎

**Lemma 2 with projectors [proven, given (A)].** Let ζ = x + iy, |x| ≤ h, |y| ≤ η, h² + η² = s², A = a − rel − s d > 0. In the joint form an eigenvalue e with Re e ≤ mu has

    −b − η² − rel t − s d u ≤ Re e ≤ mu,    |Im e| ≤ 2hη + rel (R² + t) + s d (R² + u),    R² = (mu + b + η² + rel t + s d u)/A.

*Proof.* For the unit eigenvector v put K² = |Dv|². Then Re e ≥ aK² − b − η² − rel(K² + t) − s d(K² + u). With Re e ≤ mu this gives K² ≤ R², and A K² ≥ 0 gives the lower end. The imaginary part is that of
ζ·ζ, C and the joint term. ∎ In the separate form (6)' keeps its terms in h√K and gets A, s d u and s d(R_1² + u) in the same places.

**How large is d? [estimate]** Largest value over the k and directions sampled, at |ζ| = 0.03, real and complex ζ:

| u (Ry) | 0.25 | 0.5 | 1 | 2 | 4 | 8 |
|---|---|---|---|---|---|---|
| E alone | 0.335 | 0.316 | 0.291 | 0.259 | 0.218 | 0.172 |
| kinetic part alone, at most 1/√u | 1.994 | 1.404 | 0.999 | 0.707 | 0.500 | 0.354 |

At u = 2 E is about a third of the kinetic part, **not small**. In (B) it does more harm than that, because Y_g is large (small gap): it narrows the strip from 0.0272 to 0.0194. We had expected it to hardly matter.

**Together they are no larger than the kinetic part.** The joint norm was 0.7015 at u = 2 and 0.497 at u = 4, against 0.7071 and 0.5. We tried to break the joint slope 1/√u with a wave placed exactly where the
kinetic part is largest, along six directions, with real, imaginary and random ζ, u from 1 to 12 Ry: the largest slope times √u was 0.998. With h ≥ 0 the projectors act on core-like components and the kinetic
step on others, but that is a picture, not an argument. With d = 1/√u and u = Y_g, (B) is exactly the old strip, so the term would cost nothing.
**[open]**: a proven upper bound of the joint norm at every grid point and in all complex directions. E has rank at most 10 and is a linear term plus O(|ζ|²), so we expect a small matrix per k₀, but have not worked it out.
The headline uses d = 1/√u and depends on this.

**Where it is needed, and one necessary condition (added 2026-12-30).** (B) needs the joint slope at the grid points k₀ and at u = Y_g. For argon in the central case (mu 0.637, g 0.127, best a = 0.4, b = 1.395) Y_g = 5.40 Ry; 5.38 in the low and 5.51 in the high case [estimate].
For *arbitrary* k₀, D may be parallel to ζ with |D| = q. To first order in ζ the diagonal element for this wave is |ζ|(2q + v′(q))/(q² + u), v(q) = v(q,q) the diagonal of V_nl, and it bounds the norm from below. At q = √u it is (|ζ|/√u)(1 + v′(√u)/(2√u)). So the slope 1/√u can hold for all k₀ only if v′(√u) ≤ 0.
For argon v falls at every q sampled, 0.02 to 12 bohr⁻¹, and the factor in the last bracket is 0.9906 to 0.992 for u from 0.1 to 8 Ry, 0.9908 at 5.4, and 0.9983 at 30 [tested, `experiments/rhfnonlocal/diagv.py`]. The conjecture is not refuted, with less than 1% of room. The coupling between different waves is not tested by this.

**A trap: do not cut the projectors in the strip.** Cutting them at |k+G| ≤ K_c makes H(k) jump in k, because waves enter and leave, and analyticity is lost. (The cut of W is in G and has no such problem.) The strip
must use the full projectors. The cut is allowed only inside the proof at one k, with its norm charged there.

## 2. (3)' without the diamagnetic inequality

**It fails for argon itself [tested].** If it held, b would be largest at k = 0. For a = 0.5, 160 Ry, b is 2.07 at Γ and **2.50** at another of the four k tried.

**Keeping it for the local part and dropping V_nl ≥ 0 is valid [proven]** (D² (1−a) + W + V_nl ≥ (1−a)D² + W for h ≥ 0) **but useless:**

| a | 0.1 | 0.2 | 0.3 | 0.35 | 0.4 | 0.5 |
|---|---|---|---|---|---|---|
| b with V_nl, largest of four k [estimate] | 0.67 | 0.83 | 1.05 | 1.19 | 1.38 | 2.50 |
| b without V_nl, at Γ [estimate] | 14.0 | 15.0 | 16.0 | 16.5 | 17.1 | 18.4 |

The local part alone has a level at −13.2 Ry, which the projectors push up. The strip would fall to 0.0114: no grid at all with our trial vectors, 3,300 CPU h with perfect ones.

**Replacement [proven, given (A)].** Let (3)' hold at k₀ with a, b, V_nl included, and let δ = |q| d with d the joint slope at u for real q. Then at k₀ + q it holds with a' = (a − δ)/(1 + δ) and b' = b + uδ(1 + a').
*Proof.* H(k₀+q) ≥ aD² − b + q² − δ(D² + u) and a'|D+q|² ≤ a'(D² + q² + δ(D² + u)), the latter by the kinetic slope, which is at most 1/√u; take d as the larger of the two. Subtract: the coefficient of D² is
a − a' − δ − a'δ = 0, the rest at least −b − uδ(1 + a'). ∎ A 16³ mesh (145 orbits) covers all k. The grid goes from m = 87 to 95 and the cost from 156 to 201 CPU h [estimate], plus 1.5 to 9 for the 145 proofs; the 9 uses
0.06 CPU h each, the hcp helium figure. That proof has since been read by a second reader and found sound; we use it for costs only.

**Indefinite h.** Dropping V_nl is then not allowed; its negative part would have to be charged. The replacement and the lemmas never use the sign of h. Tests with an indefinite h, strong off-diagonal element included, pass.

## 3. One k-point

**(8N) [proven].** V_nl joins the known block between P and Q_1. Between P and the outside Q_2 the row norm of W stays as it is, for W alone, and for h > 0

    ‖P V_nl Q_2‖ ≤ ‖h^{1/2} β_Pᵀ‖ ‖h^{1/2} β_{Q_2}ᵀ‖      (for any h: |h| in place of h)      (C)

is added to w_2. *Proof.* V_nl = (h^{1/2}βᵀ)ᵀ(h^{1/2}βᵀ), and w_2 + c‖X_P‖‖X_{Q_2}‖ in (8N) is only used as a bound of ‖P(H + cXX*)Q_2‖. The Q–Q part uses (3)', now with V_nl. ∎ Beyond 300 Ry the second factor is
Gaussian small. **(6N)** holds for any self-adjoint H with (3)' and (7N).

## The estimator and the ground state [tested]

- **Helium comes back**: strip 0.0711, m = 38, 2.7 CPU h, inside the range of 36 to 42 set before. At m = 40 the width is 4.0e-4; the certificate has 5.07e-4, so we are somewhat optimistic.
- **Argon against DFTK**, 80 Ry, 4³ grid: energies agree to 5e-10 Ry, five levels at Γ, X, L and a general k to 1.02e-5 Ry, projectors included.
- **Gap**, direct at Γ, and no smaller one on the grid: 0.26328 (80 Ry, 4³), 0.26338 (120 Ry, 4³), 0.26380 (80 Ry, 6³), 0.26382 (80 Ry, 8³). Levels 4 and 5 at 0.5105 and 0.7743 Ry, bottom at −0.541.
  This is the rHF gap, not the gap of real argon. Helium has 0.72.

## Cost for a width of 1e-3 Ry per cell [estimate]

Time per k: trial vectors at 280 Ry 10.1 CPU s, products and residual 5.5, densities 1.7, count at 20 Ry 6.2, together 23.4 at a general k. Times 38/24, the measured over the estimated time for hcp helium: 37.0 s.

| case | strip | m | orbits | CPU h |
|---|---|---|---|---|
| low: nu at band 5, half the time, no loss from trial vectors | 0.0283 | 81 | 12,341 | **63** |
| **central, joint bound** | 0.0272 | 87 | 15,180 | **156** |
| high: nu 0.02 lower, b 5% higher, twice the time | 0.0258 | 92 | 17,872 | **367** |
| central, (3)' carried from the 16³ mesh | 0.0253 | 95 | 19,600 | 201 |
| separate bound, proven form: low / central / high | 0.0202 / 0.0194 / 0.0184 | 113 / 121 / 128 | up to 46,849 | 167 / 408 / 963 |

The 201 is the more honest central number for a proof as we know it. The other cases leave out the 1.3.

**What it is made of**, everything else as in the central case:

| changed | m | CPU h | factor |
|---|---|---|---|
| new terms zero, same W, gap and b | 86 | 151 | nonlocal term, joint: **1.03** in k-points and hours |
| separate bound | 121 | 408 | nonlocal term, separate: **2.7** in both |
| nu 0.707 above band 4 as for helium, instead of 0.254, joint | 33 | 10.0 | the gap: **16** |
| the same, separate | 46 | 25 | the gap: 16 |

Per k-point the projectors add at most a few percent: 0 to 9% on 80 products with H, within the timing noise, 13% on the small residual, nothing on the count.
Switching the projectors off for real is no fair comparison: in the same W the four lowest levels become −13.2 and −3.07 (three times), with a gap of 2.9 Ry, and our own ground state did not converge.

**What a better bound could gain.** 20 CPU h allows m = 42 (1,903 orbits), so a strip of about 0.055, twice ours. The quantity that Lemma 1 bounds stays positive up to 0.142 at Γ, the smallest of four k tried
(25 Ry, imaginary shifts), five times ours. The loss is in going through a and b. Showing that positivity directly at each k₀, with a matrix, might make argon affordable. We have not worked it out, and the extra matrix has a cost too.
Worked out since: [`direct-strip.md`](direct-strip.md).

## The zone checker, not written

**Time per orbit:** 37 CPU s central (18 to 74), trial vectors included. Near Γ the count needs 40 Ry instead of 20 and takes about 35 s instead of 6 [tested].

**To write for any crystal with N > 1:** the density of the trial state, the loop over orbits with log and resume, c_w and the energy sum for N bands, the certificate file.
**On top for projectors:** enclosures of β and its cut tail, the bound of the joint norm (A), the new terms in (5)', (6)' and (8N), (3)' on a coarse mesh.

## Least certain

1. **The joint slope d ≤ 1/√u** is sampled, not proven, and the headline depends on it. If it fails, the separate form gives 408 CPU h, and even there the slope of E is sampled.
2. **Time per k.** Measured at one general k in our own float rehearsal and scaled by hcp helium's 38/24. The points near Γ are dearer and not weighted in, so 156 is more likely low than high.
3. **b(a)** is the largest of four k. If other k have larger b at a ≈ 0.3 to 0.45, the strip shrinks. The coarse mesh would show it.
4. The 5× room in the strip was computed with 25 Ry and four k. It says that the method has slack, not that a proof exists.
5. The width leaves out the mismatch of the densities and the cut tails; both make it larger.

None of these turns the no-go into a go: the low case, with half the time and no losses, is three times the limit.

**Neon** is no way out: gap 0.26 in rHF (one run, 150 Ry, 2³), a much harder potential, and an indefinite h. **Silicon** has no rHF gap (−0.05 Ry, 30 Ry, 4³): every bound here fails on it.

## Sources

- Hartwigsen, Goedecker and Hutter (1998), arXiv:cond-mat/9803286: projectors in Fourier space and Table I. **Read.** Goedecker, Teter and Hutter (1996): **not read**; the 1998 paper contains the formulas used.
- CP2K, `data/GTH_POTENTIALS`, master, fetched 2026-12-28, https://raw.githubusercontent.com/cp2k/cp2k/master/data/GTH_POTENTIALS. **Read**; agrees with Table I for argon.
- Lattice constant: Peterson, Batchelder and Simmons (1966), Phys. Rev. 150, 703. **Abstract only.**

Numbers: [`results.toml`](../experiments/rhfnonlocal/results.toml), [`dftk.toml`](../experiments/rhfnonlocal/dftk.toml). Commands: head of
[`estimate.py`](../experiments/rhfnonlocal/estimate.py). Tests: `tests/test_rhfnonlocal.py`.
