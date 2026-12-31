# A certified lower end for fcc helium with the direct strip bound

**Status: sections 1 to 3 were written and committed before any code and before any number of this task.** Results follow below them once there are any.

The model is that of [`rhf-local-psp.md`](rhf-local-psp.md): fcc helium, a = 7.4 bohr, GTH-PADE local pseudopotential, reduced Hartree-Fock (no exchange, no correlation), one electron pair per cell. It says
nothing about real helium. Ry and bohr. [proven] has a complete proof in our notes, [certified] was accepted by a checker, [tested] is a float comparison, [estimate] a float number that nothing certifies.
Primes mark equations of [`rhf-kgrid-3d.md`](rhf-kgrid-3d.md), (6N) to (8N) those of [`rhf-block-kpoint.md`](rhf-block-kpoint.md), (S) and Lemma 2 those of [`direct-strip.md`](direct-strip.md).

## 1. The target

- Reference: the float energy −1.4058218 Ry per cell ([`fcc-hcp-helium.md`](fcc-hcp-helium.md)). It is no bound.
- **Success: L ≥ −1.4058238 Ry**, 2 µRy below the reference. The estimate is 1.2 µRy.
- If the pilot (6 orbits) projects more than 2 µRy on every grid within 3 CPU h, there is no run.
- L > −1.405821 means that something is wrong.

## 2. From the exact energy to L

E_inf(V) is the infimum of the energy per cell over all states of the infinite crystal with one pair per cell. V^c is V cut at |G| ≤ R, rho the density in the certificate (a finite sum with rational coefficients), H(k) = |k + G|² + V^c + V_rho.
λ₁(k) ≤ λ₂(k) ≤ ... are the levels of H(k). ⟨ ⟩ is the mean over the m³ grid and ∫ the mean over the Brillouin zone.

| | step | source | what the checker computes |
|---|---|---|---|
| 1 | E_inf(V) ≥ E_inf(V^c) − 2τ, τ = Σ_{\|G\|>R} \|V_G\| | rhf-local-psp §2, reduction | τ from above: a direct sum, then (2), which needs (R' − 2c) r_loc ≥ √2 |
| 2 | E_inf(V^c) ≥ inf_γ 2∫Tr[H(k)γ_k] − ½D(rho, rho) | (2)' of rhf-kgrid-3d: D(ρ_γ − rho, ρ_γ − rho) ≥ 0. True for **every** rho of the right charge | ½D from above, an exact rational times a ball for kappa |
| 3 | inf_γ ∫Tr[H(k)γ_k] = ∫λ₁ | (2)', if one mu has exactly one level of H(k) below it at every real k | (S) at v = 0 with **one** mu, at every orbit |
| 4 | ∫λ₁ ≥ ⟨λ₁⟩ − A_f, A_f = R_box Σ_{R≠0} e^{−ηm\|R\|} | (7)' and the corollary of direct-strip | (S) at v = η² and at v = 0 at every orbit, the box of Lemma 2, `shell_sum` with (14)' |
| 5 | λ₁(k₀) ≥ l(k₀) | (6) of rhf-local-psp, with (7) | the frozen `kpoint.check`, once per orbit |
| 6 | ⟨λ₁⟩ = Σ size · λ₁(representative) / m³ | symmetry of V^c + V_rho: 48 operations and G-translations | orbits and sizes against the full list of m³ points |

Together, every term rounded downwards:

    L  =  2⟨l⟩ − 2A_f − ½D(rho, rho) − 2τ   ≤   E_inf(V).

This is the lower side of (10) in rhf-local-psp §8. The rounding δ of the coefficients of H is inside l.

**What is not in it.** The density mismatch, B of (8)', alpha of (9)' and c_w belong to the upper end. In step 2 a wrong rho makes L worse, never false. So rel = 0 throughout. The checker still reports the
mismatch |rho~ − rho|, because it shows how much width step 2 costs: ½|rho~ − rho|² on the grid.

**Step 3 is a condition of its own.** The corollary allows another mu at every k₀, and then there is still one analytic function λ₁ in the strip. It does not exclude a second band below the top of the first one at another k.
Then the infimum in step 3 would be lower than ∫λ₁.

## 3. The hypotheses of the lemma for N = 1 and a local potential

There are no projectors (d₁ = r = 0) and rel = 0. At a grid point k₀ let D = k₀ + G, T = |D|², x the normalised trial vector, Λ = ⟨x, Hx⟩, v either η² or 0, and

    α₁ = σa − h/√u,    α₀ = (1−σ)nu − σb − mu − v − h√u,    P₀ = mu − Λ + v − h²,
    M_ij = 4 Σ_K (D_i − ⟨D_i⟩)(D_j − ⟨D_j⟩)|x_K|² / (α₀ + α₁|D_K|²).

    h |2⟨D⟩| + v λ_max(M)  <  P₀.                                                                                          (S)

This is (S) of direct-strip times P₀: P₀ is a number, sup_e of e·⟨2D⟩ is its length, and Q(2D_j)x has the components 2(D_j − ⟨D_j⟩)x_K. **The sign of v:** minus in α₀, plus in P₀.

| hypothesis | where it is verified | at every orbit? |
|---|---|---|
| H is the Hamiltonian with V^c and this rho, T-form domain, W real, bounded, finite | V^c + V_rho is a finite cosine sum by construction; the rounded coefficients cost δ | same H for all k |
| (3)': aT ≤ H(k) + b | `kinetic` at k = 0, for each pair (a, b) in the certificate. It holds at every k by the diamagnetic inequality. Any other pair is a chord of two of them, and the checker forms b itself from the weight | once for all k |
| x is one normalised vector in the domain of T | a finite integer vector; norms are exact integers | yes |
| (7): ⟨q, Hq⟩ ≥ nu \|q\|² for q ⊥ x | `kpoint.check`: the count (8) with an integer factorisation and its residual, with **the same integer vector x** that enters Λ, ⟨D⟩ and M | yes |
| Λ < mu < nu | balls. Λ from above by `kpoint.check` | yes, for both mu |
| σ ∈ [0, 1], u > 0 | exact rationals | yes |
| α₁ ≥ 0, α₀ > 0, P₀ > 0 | balls, at v = η² and at v = 0 | yes |
| (S) at v = η² | balls. M is summed over shells of T, each with T at its lower edge, which can only enlarge M as α₁ ≥ 0. λ_max(M) < c is proven by the three leading minors of c − M | yes |
| (S) at v = 0 with the same data | the same routine | yes |
| (S) at v = 0 with one mu for all k₀ | the same routine with the common mu; σ, a, u may differ from k to k | yes |
| h is at least the covering radius of the grid | not in the certificate: h = (√5/2)(2π/a)/m is computed from m | once |
| the balls cover all real k | every one of the m³ points is in one listed orbit; an orbit's points have the same levels and the same constants, as the 48 operations are orthogonal and leave V^c and V_rho unchanged | once |
| the levels stay in a fixed box | Lemma 2 with one pair, A = a > 0, mu + b + η² ≥ 0, the largest mu of all orbits | once |

One η is used for all orbits. The other parameters (mu, a, σ, u) come from the certificate and are different at each. A bad choice makes the checker refuse; it cannot make L wrong.

**Every hypothesis can be verified at every k-point, so nothing stops the task here.** (3)' is the only one that is carried from k = 0 to the other k by a proof, not by a computation, as in the energy that is already certified.

**Fail closed.** A comparison of balls that is not decided counts as false. An orbit without an accepted result, a second result for the same orbit or a certificate with an unknown or a doubled field is a refusal.

**Least certain, before the run.** (a) The lemma (S) had a second reading, but it was used only in float estimates until now. (b) Whether the slack in the levels stays at 1.1 µRy with trial vectors up to 600 Ry. (c) The time per orbit with R = 42 instead of 30.

## 4. The checker and the certificate

[`experiments/fcclower/check.py`](../experiments/fcclower/check.py) reads a certificate and trusts none of it. The box for V_G, the inequality (3)', the count (8) and the exact Rayleigh quotients are the frozen routines of
`experiments/rhfpsp/`. This checker has its own (S), box, covering radius, list of orbits and sum for L.

[`certificates/helium-26.json`](../experiments/fcclower/certificates/helium-26.json) (129 kB) holds rho, the grid, the cutoffs, the pairs (a, b), nu, U, the common mu, η, and (mu, a, σ, u) for (S) with the mu of the orbit and (a, σ, u) for (S) with the common one. **It holds no trial vectors.**
As for the energy that is already certified, the checker finds them with a float solver, rounds them to integers, and proves everything about the integers. A bad solver can only cause a refusal or a lower L.

[`make.py`](../experiments/fcclower/make.py) writes the certificate from the density of the earlier run and a float search at every orbit. Nothing in it is trusted.
Its η is 0.99 times the smallest one the search found, 0.14145 at orbit 482, k = (25, 1, 1)/26. For the energy any common mu between −0.078 and 0.446 Ry would do at every orbit by the floats; the certificate has the middle, 0.18388.

## 5. Tests

[tested] [`tests/test_fcclower.py`](../tests/test_fcclower.py), on a small model with a soft potential and a coarse grid unless said otherwise.

- **Against floats.** α₀, α₁, P₀, h|⟨2D⟩|, M and the slack in (S) agree with a dense float calculation and with the estimator of `rhfstrip`, at v = η², at v = 0 and with the common mu. The same at three orbits of the helium certificate,
  with vectors up to 150 Ry. M is never below the float one. The bounds on the levels hold those of a dense diagonalisation, and h is attained at the deepest hole of the grid.
- **Corrupted certificates, all refused:** a wrong common mu or a wrong mu at one orbit, η 10% larger, a missing orbit, a wrong weight, an orbit twice, bad σ, u and a, wrong constants, unknown or doubled fields.
  The first six also on the helium certificate itself: η and the two mu at its tightest orbit, 482, with a vector up to 150 Ry; the orbits before any work is done.
- **A changed coefficient of rho** is not an error, since L is a lower bound for any rho. It lowers L, and the log of the old certificate is not used for the new one. On the small model only.
- **Wrong formulas.** Two waves with one coupling give a case in which (S) is attained: the largest η the checker accepts is where the conclusion of the lemma starts to fail. With the sign of η² flipped in α₀, with half of M, or
  with 2η² in P₀, the checker accepts an η at which the conclusion is false. The same without the shift h|⟨2D⟩| in (S), and without h√u in α₀. The right source refuses each of these cases.
