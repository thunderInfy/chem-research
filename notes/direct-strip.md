# A direct strip bound with S = 1 − 2P

RESULT TO COME: the proof below was finished before any strip or cost of a real crystal was computed with it.

[proven] has a complete proof here, [tested] is a float comparison, [estimate] a float number that nothing certifies, [open] is open. Primes mark equations of
[`rhf-kgrid-3d.md`](rhf-kgrid-3d.md), (6N) to (8N) those of [`rhf-block-kpoint.md`](rhf-block-kpoint.md). Ry and bohr. The projectors V_nl(k) = β(k) h β(k)ᵀ are those of
[`nonlocal-scoping.md`](nonlocal-scoping.md), continued to complex k without conjugation.

## 1. Statement

k₀ is a grid point, D = k₀ + G, T = |D|², H₀ = H(k₀) = T + W + V_nl(k₀). X holds N orthonormal vectors in the domain of T, P = XX*, Q = 1 − P, Λ = X*H₀X. ζ = x + iy with x, y ∈ R³,
|x| ≤ h (covering radius of the grid), |y| ≤ η, and v = η². V'_j is the derivative of V_nl in k_j at k₀, G_j = 2D_j + V'_j. C is any operator with
|⟨f, Cg⟩| ≤ rel |(T+t)^½ f| |(T+t)^½ g|: the error of the density in (8)'.

**Assumed at k₀:**

- (3)': a_i T ≤ H₀ + b_i for some pairs (a_i, b_i). It then holds on the chords between them too, since it can be averaged.
- (7N): ⟨q, H₀q⟩ ≥ nu |q|² for q ⊥ ran X. Its hypothesis is what the count (8N) proves, with the same X.
- For V_nl: |⟨f, (e·V')f⟩| ≤ d₁ ⟨f, (T+u₁)f⟩ for real unit e, and R(ζ) = V_nl(k₀+ζ) − V_nl(k₀) − ζ·V' obeys |⟨f, Rg⟩| ≤ r|ζ|² |(T+u₂)^½ f| |(T+u₂)^½ g|. Both are 0 without projectors.

**Choose** mu, σ ∈ [0, 1], (a, b) from the first line, u, u₁, u₂ > 0, and put K = α₀ + α₁T, a diagonal matrix, and P₀, an N × N matrix:

    α₁ = σa − h/√u − h d₁ − (h²+v) r − rel
    α₀ = (1−σ) nu − σb − mu − v − h√u − h d₁u₁ − (h²+v) r u₂ − rel t
    P₀ = mu − Λ + v − h² − (h²+v) r X*(T+u₂)X − rel X*(T+t)X

**Lemma [proven].** Let Λ < mu < nu. If α₁ ≥ 0, α₀ > 0, P₀ > 0 and, with e over the real unit vectors,

    h sup_e ‖P₀^−½ X*(e·G)X P₀^−½‖  +  v sup_e ‖K^−½ Q(e·G)X P₀^−½‖²  <  1                                   (S)

at v = η², and the same with v = 0, then for all |x| ≤ h, |y| ≤ η and all such C, no point of the spectrum of H(k₀+ζ) + C has real part mu, and exactly N levels have real part below mu.

At v = 0 only the real shift has to be paid for; the second condition is weak and never decided a case here.

## 2. Proof

Let S = Q − P = 1 − 2P: Hermitian, S² = 1, and it keeps the domain of T. Write u = q + p with q = Qu, p = Pu = Xc, and A = H(k₀+ζ) + C − z with Re z = mu,

    A = H₀ − z + x·G + i y·G + x² − y² + 2i x·y + R(ζ) + C.

**Step 1, what drops out.** For a Hermitian M, Re⟨Su, Mu⟩ = ⟨q, Mq⟩ − ⟨p, Mp⟩: the P-Q blocks cancel. *So the residual PH₀Q of the trial vectors does not appear at all*, nor do the P-Q blocks of x·G. For i times
a Hermitian M, Re⟨Su, iMu⟩ = −2 Im⟨q, Mp⟩: the Q-Q and P-P blocks cancel. That removes Im z, 2x·y, and the unbounded part Q(y·G)Q.
This needs G_j Hermitian. For V'_j it holds because β(k) and h are real for real k and h is symmetric: the first-order part is anti-Hermitian for an imaginary shift, **whatever the sign of h**. Together

    Re⟨Su, Au⟩ = ⟨q, (H₀ − mu + x·G + x² − y²) q⟩ − ⟨p, (H₀ − mu + x·G + x² − y²) p⟩ − 2 Im⟨q, (y·G) p⟩ + Re⟨Su, (R + C)u⟩.

**The sign of η² [a correction].** It is −y² on Q and **+y² on P**: the imaginary shift lowers H, which hurts above mu and helps below. Our first sketch had minus on both, which was safe but wasteful.

**Step 2, R and C.** |⟨Su, Cu⟩| ≤ rel |(T+t)^½(q−p)| |(T+t)^½(q+p)| ≤ rel (|(T+t)^½q|² + |(T+t)^½p|²), by 2αβ ≤ α² + β² and the parallelogram identity. So there is no cross term. The same for R with r(h²+v) and u₂.

**Step 3, Q.** ⟨q, H₀q⟩ ≥ (1−σ) nu|q|² + σ⟨q, (aT − b)q⟩ by (7N) and (3)'. This is where a *true* bound on Q is needed, and (7N) is one: nothing is lost to the residuals. Next
2⟨q, (x·D)q⟩ ≥ −2h|Dq||q| ≥ −(h/√u)⟨q, (T+u)q⟩, ⟨q, (x·V')q⟩ ≥ −h d₁⟨q, (T+u₁)q⟩, and x² ≥ 0 is dropped. The Q part, with its share of step 2, is at least ⟨q, Kq⟩.

**Step 4, P.** The P part is at least ⟨c, (P₀ − X*(x·G)X)c⟩, and P₀ − X*(x·G)X ≥ (1 − h sup_e‖P₀^−½X*(e·G)XP₀^−½‖) P₀.

**Step 5, the cross term.** As q = Qq, 2|Im⟨q, (y·G)p⟩| ≤ 2|K^½q||K^−½Q(y·G)Xc| ≤ ⟨q, Kq⟩ + |K^−½Q(y·G)Xc|². K does not commute with Q, and it need not. So for |y|² = v the form is ≥ 0 if (S) holds, and it is
≥ δ|u|² for some δ > 0: (S) is strict, so it survives replacing K and P₀ by K − δ and P₀ − δ.

**Step 6, smaller |y|.** Fix c, x and the direction e of y, and let v' = |y|² run over [0, η²]. The Schur form ⟨c, (P₀(v') − X*(x·G)X)c⟩ − v' Σ_K |(Q(e·G)Xc)_K|²/(α₀ + α₁T_K) is concave in v': P₀ is affine, and
v'/(κ − λv') is convex while κ, κ − λv' > 0 and λ ≥ 0. It is positive at both ends, hence between. α₀, α₁ decrease in v' and are largest at 0.

**Step 7, no spectrum on Re z = mu.** Re⟨Su, Au⟩ ≥ δ|u|² gives |Au| ≥ δ|u|. The adjoint A* is the same expression with −y, C*, z̄, and (S) covers it. So A is injective with closed range, and so is A*: A is invertible.

**Step 8, the count.** All conditions hold for (τζ, τC), 0 ≤ τ ≤ 1. Lemma 2 (as it stands) keeps the levels with Re < mu in a fixed box, so the Riesz projection onto them is continuous in τ and its rank constant. At τ = 0 it is N: H₀ < mu on
ran X and ≥ nu > mu on its complement. ∎

**Corollary: mu may depend on k₀ [proven].** Where the balls of two grid points overlap, both {Re < mu₁} and {Re < mu₂} hold exactly N levels. One set contains the other, so they are equal. Hence f(k), the sum of the N levels of lowest real part, is
one analytic function in the whole strip |Im k| ≤ η, and the contour need not be the same for all k. The balls cover the strip because every real k has a grid point within h. In (7)' and (8)' the box is taken with the largest mu in use: the boxes of the
others lie inside.

**Lemma 2 is used as it is**, with its own (a, b) and s² = h² + η². It does not use the strip bound. Its constants grow with η, and that is in every cost below. With projectors it still needs its slope d for complex ζ, assumption (A) of `nonlocal-scoping.md`.

## 3. Computing it

- **All directions.** e ↦ ‖M(e)‖ is convex and even for M linear in e. So its largest value on the unit ball is at most that at the vertices of any polytope around the ball. We use a refined icosahedron (up to 1.6% larger). No
  approximation: every vertex gives one N × N matrix. For N = 1 the sup is the largest eigenvalue of a 3 × 3 matrix.
- **The Gram matrix** of the columns QG_jX is 3N × 3N. It is split into 60 shells of T, each with K at its lower edge; K increases with T, so this is on the safe side.
- **Parameters** (mu, σ, a, u, u₁, u₂) by a direct search. Any choice is valid, so a poor optimum costs strip and never correctness.
- **The real shift** is paid with (3)' and |x| ≤ h; the grid points are the centres. No additional centres are used.
- **Provable per k₀:** Λ, the Gram matrix, d₁ (a form of rank ≤ 2p in each direction, linear in e, so again finitely many vertices). **Sampled so far:** r. For fixed direction R(xz)/x² is analytic in x, so the radius |ζ| = s covers the smaller ones,
  but directions in C³ are only sampled.

## 4. Tests [tested]

[`tests/test_rhfstrip.py`](../tests/test_rhfstrip.py), under a minute. Trial vectors are always perturbed eigenvectors.

- Four random complex Hermitian families (N = 3), fcc helium at three k, argon with projectors at two k, and a strongly indefinite h at one, all at 12 Ry. At 99.99% of the bound, 38 shifts each with |x| = h real parts, with and without C (half of the C are the ones
  that lower the form most): the form is positive and N eigenvalues lie below mu. No violation.
- On two plane waves with one level each side of the gap (S) is attained. With +η² on Q, or with the real shift left out, the bound exceeds the truth and the test sees it.
- The Hermitian part of V_nl(k₀+iy) − V_nl(k₀) falls by 4 when y is halved, also for indefinite h.
