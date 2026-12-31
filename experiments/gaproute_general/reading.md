# Reading of the combined block and curvature lemma

## Independent conditions obtained from section 5 of the older note

I use D(k) for the kinetic diagonal, P(k) for the map from a finite column space, Z(k) for P(k)hP(k)*, and F = J ∪ I for the finite set of waves. I assume v is bounded self-adjoint, the columns are in ℓ², and the stated upper second derivative bound is per unit length with continuity up to the endpoints. Take C₂ nonnegative, enlarging it if necessary. The common form domain is the set of f with Σ |G|² |f_G|² finite. All subspaces and adjoints are complex. A scalar in a matrix inequality multiplies the identity.

Let ℓ bound all vertex distances. My vertex threshold is

    d = (1 + C₂/2) ℓ² (1 − 1/p)/2,      α = β′ + d.

Fix a single matrix T on J with at most n columns for the whole cell. Embed its columns by zero outside J. At vertex i the following checks suffice. Suppress i in D and P. Take b ≥ ‖v‖, D_Q ≥ q Id, s ≥ ‖P_Q‖ and H₀ ≥ ‖h‖. The bounds on Q must be proved, for example by a kinetic cutoff and a sum of squared column tails. Put

    c = q − b − H₀ s² − α > 0,
    E = (v²)_FF − (v_FF)²,
    R = (1 + t) E + (1 + 1/t) s² P_F h² P_F*,      t > 0,
    M = D_F − α + v_FF + P_F h P_F* − R/c.

Check M + TT* ≥ 0 at every vertex. This is one finite test. Equivalently for the purpose of sufficiency, one can first lower D_I to any proved diagonal lower bound and apply the following smaller tests to the resulting M. Take A = M_II ≥ a Id with a > 0, B = M_IJ and any complex X of the shape of B. Check

    M_JJ + TT* − X*B − B*X + X*AX − (‖B − AX‖_F²/a) Id ≥ 0.

Only the excluded space needs to be common. The tail estimates, t, a and X can be local. If the mixed products are available, one can replace R by the exact matrix (v+Z)_FQ (v+Z)_QF.

Indeed the shifted Q form is at least c. For u on F its coupling vector is y = v_QF u + P_Q h P_F* u. The squared norm of the sum is at most u*R u by weighted Cauchy and E = v_FQ v_QF. For any form vector w on Q, c‖w‖² + 2 Re ⟨w,y⟩ ≥ −‖y‖²/c. Thus M is a lower bound after allowing all tails. Completing the I square costs B*A⁻¹B. Subtracting X*B + B*X − X*AX from that cost leaves (B−AX)*A⁻¹(B−AX), bounded by the displayed scalar. On S = ker T* the added term vanishes. This proves the vertex lower bound α on S.

For fixed f in S in the form domain, the H form minus (1+C₂/2)|k|²‖f‖² is concave on every segment. At k = Σ t_i k_i with convex weights, the form therefore loses at most (1+C₂/2)‖f‖² times

    Σ t_i |k_i−k|² = ½ Σ_{i,j} t_i t_j |k_i−k_j|² ≤ ½ ℓ² (1−1/p).

This gives β′ throughout on S. Its codimension is at most n, so min-max gives λ_{n+1} ≥ β′, counting from one with multiplicity. The discrete kinetic diagonal tends to infinity and the perturbations are bounded, giving compact resolvent. No derivatives of eigenvalues or of the eliminating matrices are needed.

## Verdicts after reading the newer note

**Lemma 7 is SOUND in the setting of the notes.** I found no counterexample to the implication. The decisive point is that the vertex tests bound the original form on one fixed subspace. Only that form is interpolated. In the table, GAP marks a missing justification or qualification that can be supplied. The two WRONG entries concern literal readings of the prose after Lemma 6′. Neither inequality is needed in that form for Lemma 7.

| Item | Verdict | Finding |
|---|---|---|
| 1. Positive and negative splits, r | SOUND | Both completed squares have the right sign and both tail coefficients are sharp. |
| 2. Tail floor and raised threshold | SOUND | The shift is α on all three blocks, including Q. |
| 3. E and the surviving coupling | SOUND | After the split the entire remaining off-diagonal block to Q is v_QF. |
| 4. Lower kinetic diagonal on I | SOUND | Each replacement subtracts a positive diagonal at that vertex. |
| 5. Complex X and the residual | SOUND | The residual costs its squared Frobenius norm divided by a, times the identity. |
| 6. T and the vertex choices | SOUND | One common kernel suffices, even with deficient rank. Fixing the matrix itself is sufficient. |
| 7. Free waves | SOUND | Changing the excluded directions can give a false certificate even for the full lattice. |
| 8. Lemma 6′, α and L | SOUND | Segment concavity suffices on the common form subspace. |
| 9. Domain and implicit hypotheses | GAP | The form interpretation and the justification on infinite Q should be explicit. |
| 10. Derivatives of P | SOUND | A uniform supremum of the displayed expression is an admissible C₂. |
| 11. “C₂ ≤” for a supplied bound | WRONG | An arbitrary admissible C₂ need not be at most that expression. |
| 12. Necessity of bounding those lattice sums | WRONG | One can certify curvature directly, including by cancellation. |
| 13. Schur margin warning | SOUND | The two-by-two example explains the issue. A cell counterexample to the shortcut is given below. |
| 14. Old mesh and exact H | SOUND | The geometry transfers. The interpolation must use the operator with the curvature bound. |
| 15. Combined finite tests | SOUND | No violation in 6,600 numerical cases and 2,000 additional rational cases. |

## 1. Positive and negative splits, r

Write F = 𝒫. At one vertex set x = h₊^{1/2}P_F* u and y = h₊^{1/2}P_Q* w. Then ‖x+y‖² is the full positive form. Its excess over the proposed lower bound is

    ‖x+y‖² − (1−η)‖x‖² + (1/η−1)‖y‖² = ‖√η x + y/√η‖².

With h₋ in place of h₊ the proposed upper bound minus the negative part's unsigned form is

    (1+ζ)‖x‖² + (1+1/ζ)‖y‖² − ‖x+y‖² = ‖√ζ x − y/√ζ‖².

Both expansions use 2 Re ⟨x,y⟩. Subtract the second unsigned form. The result has finite block Z with coefficients 1−η and −(1+ζ). The tail penalties are 1/η−1 and 1+1/ζ. Both are nonnegative in the stated ranges, so replacing each tail form by its norm times ‖w‖² in the penalty goes down. Their weighted sum is exactly r. No commutation of h₊ and h₋, orthogonality of their images under P, or realness of P is used.

My initial test kept the full finite projector block and charged the joint coupling to R/c. The note instead pays for the projector coupling in Z and r before eliminating Q. Thus the coefficient of E below is 1 instead of my 1+t, and my extra squared projector term is absent. These are different sufficient tests.

**Test and outcome.** Equality occurs at y = −ηx and y = ζx respectively, also for imaginary x. Section 13 attains both at once. Section 15 checks the whole split as a matrix, including η near either endpoint and ζ near zero or very large. Both signs and constants pass.

## 2. Tail floor and raised threshold

The form being bounded at a vertex is H−α Id. On Q the kinetic term supplies X_Q, the local term supplies at least −b, the split supplies −r and the shift supplies −α. Thus

    c = X_Q − b − α − r.

Only ‖v_QQ‖ ≤ b is needed here. My b and H₀s² were bounds for different stages of the estimate. In the note there is no additional ‖V_nl,QQ‖ to subtract. The same shift −α enters D_I and D_J. It does not enter B or the off-diagonal block to Q. The coefficient of L in α agrees with my d for the diameter choice of L.

**Test and outcome.** Small positive c is legitimate even when the cost E/c is large. If c is zero the division fails, and if c is negative the quadratic lower estimate in w is unbounded below. In section 13, changing just c to use β′ lets a wrong level pass. The same happens separately in A and the J diagonal of W. These are requirements of this test. Other proofs of a lower bound are possible.

## 3. E and the surviving coupling

After section 1, a lower form on F ⊕ Q is

    [ D_F − α + v_FF + Z    v_FQ ]
    [ v_QF                  c Id ].

In particular Z acts on all of F, so its JI and IJ blocks survive along with its two diagonal blocks. The off-diagonal contribution involving w is exactly 2 Re ⟨w,v_QF u⟩ in this lower form. Completing the square gives

    c‖w + v_QF u/c‖² − u* E u/c,
    E = v_FQ v_QF = (v²)_FF − (v_FF)² ≥ 0.

The last identity inserts the two complementary projections between the factors of v. The first square of v uses the full operator, including paths out of F. For convolution this is the full convolution square. Subtract E_JJ/c, E_II/c and E_IJ/c in the respective blocks. There is no mixed v and projector product left here. Using E alone before the split would miss such products.

**Test and outcome.** With one row v_QF = (1,i), E has first row (1,i) and second row (−i,1). Its quadratic form vanishes at (1,i) and equals 4 at (1,−i). Keeping only the diagonal fails in the latter direction. I checked the product identity in the numerical cases. Dropping E altogether passed 1,000 false targets in the rational test of section 13.

## 4. Lower kinetic diagonal on I

The older choice is x_G = |G|² + 2 min_i G·k_i. The minimum of the full vertex energies is also allowed by Lemma 7. At vertex i subtract diag(D_I(k_i)−x_I) ≥ 0 from the I block only. The inequality holds on every vector before any minimization. No comparison of the Z matrices at two different vertices occurs. After the replacement, A, B and the J diagonal have precisely the Z and E signs in the note. For the same reason the lower bound X_Q is only used at the vertices.

**Test and outcome.** At G = 0 on [−d,d] the minimum of the vertex energies is d², while the energy at the centre is zero. Thus the second choice cannot be used as an interior kinetic floor. Section 13 uses that choice at the vertices and recovers equality at the centre by paying L. The numerical tests use the older choice. Both work.

## 5. Complex X and the residual

With j on J and i on I the cross term is 2 Re i*Bj. Completing the square in i adds ‖A^{1/2}(i+A⁻¹Bj)‖² and subtracts j*B*A⁻¹Bj. For X of shape |I| by |J| put R₀ = B−AX. Expansion gives

    B*A⁻¹B = X*B + B*X − X*AX + R₀*A⁻¹R₀,
    0 ≤ R₀*A⁻¹R₀ ≤ R₀*R₀/a ≤ (‖R₀‖_F²/a) Id_J.

Consequently W contains −X*B − B*X + X*AX and the negative scalar penalty, exactly as in my test. A real X is allowed with complex B. All stars must be adjoints and the norm uses squared moduli. The scalar is subtracted on the diagonal only.

**Test and outcome.** Take A = [a], B = [i] with i the imaginary unit. X = i/a makes the residual zero and the bracket 1/a. X = 0 puts all of 1/a into the penalty. X = −i/a gives bracket −3/a and penalty 4/a. In all three cases the net cost is exactly 1/a. This works for arbitrarily small a > 0. I also compared the residual version with the exact Schur complement using perturbed complex solves in section 15.

## 6. T and the vertex choices

Extend T by zero. Then S = {f : T* f_J = 0} has complex codimension rank T ≤ n. On S the penalty contributes ½‖T*f_J‖² = 0. The factor ½ instead of my 1 merely rescales the columns. Any nonnegative coefficient works for sufficiency. A real T constrains both real and imaginary parts. No reality assumption on eigenvectors is involved.

X, a, η and ζ may vary at each vertex subject to the local checks. So may the estimates used to prove those checks. No interpolation of W, X, Z or the optimizing tail occurs. Different cells may use different subspaces and must establish their own vertex bounds, including at shared vertices.

**Test and outcome.** For n = 2 the columns (e₁,e₁) give just one constraint. Even T = 0 is legal. There were 1,482 deficient ranks among the 6,000 general cases, including 1,120 of rank zero. The statement about fixing T is sound as a rule for this certificate. Literally identical matrices are unnecessary. T and 2T have the same kernel. More generally a common subspace of codimension at most n inside all the kernels suffices, for example when the combined column span has dimension at most n.

## 7. Free waves

At k = d with 0 < d < ½ the three lowest free energies are d², (1−d)² and (1+d)² from 0, −1 and +1. At −d the last two waves exchange places. All other energies are at least (2−d)² > (1+d)². The complement of the first two at each end therefore gives α = (1+d)². With L = d² and C₂ = 0 this would predict β′ = 1+2d. The third level at zero is 1.

**Test and outcome.** For d = ¼ use J = {0,±1}, I = {±2} and Q the rest. Take T at each end to be twice the two excluded unit columns there. The penalty adds 2 to each excluded entry. With v = P = 0, X = 0, x_I = 3 and X_Q = 15/2, all local checks pass at α = 25/16. The proposed conclusion 3/2 fails. The two ranges together span three dimensions. This confirms the warning and violates the common-space hypothesis of Lemma 7.

## 8. Lemma 6′, α and L

For each fixed f in the common form subspace let φ_f(k) be the nonlocal form. On every unit-speed segment its second derivative is at most C₂‖f‖². Hence φ_f(k) − (C₂/2)|k|²‖f‖² is concave on each segment and thus on the convex cell. Apply the finite convex combination inequality to this function. With V = Σ t_i |k_i−k|² it gives

    φ_f(k) ≥ Σ t_i φ_f(k_i) − (C₂/2)V‖f‖².

The kinetic identity costs exactly V‖f‖². The local term costs zero. Thus the form at k is at least [α − (1+C₂/2)V]‖f‖². This proves the stated α for any uniform L ≥ V. Here t_i ≥ 0 and Σ t_i = 1. It suffices to have one such representation with the bound for each point. The lemma's uniform version over representations is safe. Only f in S intersected with the form domain need be tested, including their I and Q components. A bound on J alone misses the other components. There is no need for curvature control on the excluded directions.

The Taylor argument is valid for the smooth P in the note. Existence of separate directional derivatives alone would not justify treating the first derivative as a common linear functional. The concavity proof avoids that issue. Take the segment functions continuous to the endpoints with the upper second derivative bound on the relative interiors, or assume the resulting concavity directly. If derivatives are required through the endpoints as in the smooth setting, continuity there follows. Without endpoint control a function zero inside a segment and one at both ends defeats interpolation even with second derivative zero inside.

**Test and outcome.** Take a segment k perpendicular to the retained wave vectors, parameterized by t ∈ [−d,d]. Use waves 0, ±1, ±2, ±3 along the perpendicular axis, J = {0,±1}, I = {±2}, Q = {±3}. Let v = 0. Put a positive projector term s t² on each of ±1 using columns √s t e_{±1} and h = Id. Take n = 2 and both columns of T equal to 2e₀. Then C₂ = 2s, L = d². With X = 0 the vertex test reaches

    α = 1 + [1+(1−η)s]d²,        β′ = 1 − η s d².

For s ≤ 2 and d ≤ ¼, x_I = 4 and X_Q = 9 suffice. The lowest form level on S and λ₃ both equal 1+(1+s)t² throughout. The exact vertex excess is ηsd² and both interior minima exceed β′ by exactly ηsd². Dropping the curvature payment gives a false target in every case. Adding any arbitrarily large positive multiple of t² on the excluded wave leaves the curvature on S unchanged.

I checked 1,000 such rational cases with s in hundredths from 0.01 to 2, d in {1,2,3,4}/16 and η = 10^(−j) for j from 2 to 12. The smallest excess was 3/25600000000000000 and the largest was 97/80000. These exact repeated levels also test rank T < n. Letting η tend to zero shows the factor C₂/2 cannot be reduced uniformly. The kinetic coefficient 1 is attained already with s = 0.

As a separate check, move ±1 into I and retain just 0 in J. Take n = 1, T = 2e₀, s = 8, η = ½ and 0 < d ≤ ¼. The curvature on J is zero. If one used C₂ = 0 from J alone, the test would pass α = 1+2d², with the smallest I entry after shifting equal to 2d². It would give β′ = 1+d² although λ₂(0) = 1. The restriction to S therefore has to retain the high components.

## 9. Domain and implicit hypotheses

Here is the missing form argument. The reciprocal lattice has finitely many points in every bounded ball. Use the complex Hilbert space ℓ² and

    𝒟 = { f : Σ (1+|G|²)|f_G|² < ∞ }.

The inequalities |G+k|² ≤ 2|G|²+2|k|² and |G|² ≤ 2|G+k|²+2|k|² give this same domain at every k. The kinetic form is closed and bounded below. For each k, finitely many square-summable projector columns and finite Hermitian h give a bounded self-adjoint perturbation, as does bounded self-adjoint v. The sum has a closed lower bounded form on 𝒟. Its resolvent is compact by compactness for the kinetic diagonal and the resolvent identity. Equivalently a bounded ball in the form norm has uniformly small ℓ² tails. Order the eigenvalues with multiplicities starting at one.

Read every H expectation in the two lemmas as a form on 𝒟. For f ∈ 𝒟 both coordinate pieces u and w are in 𝒟. The square completion in section 3 is an inequality for **every** such w. The centre −v_QF u/c only needs to be in ℓ². If one takes an infimum of that lower quadratic over 𝒟 on Q, finite truncations of the centre approach it in ℓ² and give the same infimum. No minimizer for the original unbounded block is asserted. The subsequent I completion is finite dimensional.

If λ_{n+1} < β′ then the span of the first n+1 eigenvectors lies in 𝒟 and has a nonzero vector in the fixed subspace by codimension. Its Rayleigh quotient is below β′, a contradiction. This also proves the min-max step for Lemma 6′ without any unstated invariance of the subspace under H.

**Test and outcome.** On the one-dimensional lattice a tail proportional to 1/j² for j ≥ 1 belongs to 𝒟 but generally has no kinetic operator image in ℓ². A tail of size 1/|j| on odd j and zero on even j belongs to ℓ² but lies outside 𝒟. Such a tail occurs in v_QF e₀ for multiplication by the bounded real zero-mean function sign(cos x). Thus the distinctions matter for general bounded v. In the older note v has finite Fourier support, which makes v_QF u finitely supported. The argument above covers both cases.

Self-adjointness of v is inherited from the older note. Zero mean alone would not imply it. For this lemma the mean itself, crystal symmetry, a gap below λ_{n+1}, a positive β′, and the number of sites play no part. The partition into J, I and Q is disjoint and exhaustive with F finite. The norms and products involving Q are full-space bounds, even when obtained from finite estimates. All scalar shifts in matrix formulas mean identity multiples. The same Hilbert space and wave labels are used across a cell. These conventions, segment regularity and the quantifier on f in section 8 are the background needed for the implication.

## 10. Derivatives of P

For one unit direction, primes denote differentiation along that line. With h constant,

    V_nl″ = P″hP* + 2P′h(P′)* + Ph(P″)*,
    sup_{‖f‖=1} ⟨f,V_nl″ f⟩ ≤ ‖V_nl″‖ ≤ ‖h‖ (2‖P″‖‖P‖ + 2‖P′‖²).

Take a supremum of the right side over the whole cell and all relevant unit directions, or a proved upper bound for that supremum. It is an admissible C₂. For the Gaussian times polynomial columns stated in the note with positive Gaussian decay, derivatives through order two are again polynomials times Gaussians with fixed row phases. On compact k sets their squared moduli are dominated uniformly by a summable sequence of the form (constant)·(1+|G|)^m exp(−c₀|G|²) for some c₀ > 0. This justifies the differentiations in column norm. A finite column count then gives operator norm differentiability.

**Test and outcome.** For scalar h = 1 and P(t) = t the second derivative is 2 entirely from the middle term. For P(t) = 1+t² at zero it is 4 entirely from the outside terms. The two factors of 2 are correct. A vertex-only maximum in this estimate need not suffice. With P(t) = t(1−t²)³ on [−1,1] the displayed expression vanishes at both ends and curvature at zero is 2.

## 11. “C₂ ≤” for a supplied bound

The least nonnegative upper curvature constant is bounded above by the uniform right side in section 10. A certificate may choose that right side or any larger number. The note's inequality with C₂ on the left is true if C₂ there means the least required constant, or a choice known to lie below that expression.

**Test and outcome.** Take P identically zero and C₂ = 1. This satisfies Lemma 6′ and contradicts 1 ≤ 0. Conversely, for scalar P(t) = t and h = 1, C₂ = 0 satisfies the printed comparison 0 ≤ 2 but fails the required curvature bound. As an instruction to verify an arbitrary supplied C₂ the comparison is wrong. A safe replacement is “One may take C₂ equal to a uniform upper bound on the following expression.”

## 12. Necessity of bounding those lattice sums

The lemma asks for an upper form bound. Bounding the three column norms is one sufficient way to obtain it. Even an operator norm bound on V_nl″ can be more than is needed.

**Test and outcome.** Take h = diag(1,−1) and two identical nonzero columns, for example the same Gaussian column. Then V_nl = 0 for all k, so C₂ = 0 follows algebraically without estimating the derivative sums. This disproves the literal “must” after Lemma 6′. For a certificate using the particular norm estimate, uniform bounds for its right side are indeed needed.

## 13. Schur margin warning

For the note's matrix the complement is 1 and the smaller eigenvalue is (3−√5)/2. This establishes a difference of margins. By itself it does not demonstrate failure of the cell conclusion. I tested the shortcut both on the lattice and in a family with every elimination active.

### Failure with the older x_G and a Gaussian times polynomial

Use the integer lattice in two dimensions, k = (t,0), |t| ≤ ¼, v = 0, n = 1, β′ = ¼. Take J = {0}, I the four unit waves, Q the rest. Use one column p(G+k) with

    p(q) = q_y (1−16q_x²) exp(M(1−|q|²)),      h = −2,      M ≥ 1.

At the vertices this column vanishes on F. On the horizontal axis q_y = 0, and on the vertical unit waves q_x = ±¼. Every row in Q with nonzero q_y has |q|² ≥ 1+9/16 there. Hence the squared column tail tends to zero by Gaussian domination as M increases. Fix ζ = 1, η = ½ and choose M large enough that r = 4‖P_Q‖² < ¼ at both vertices. The old x_G is at least ½ on I and at least 3/2 on Q, so c and A at β′ are positive. E = B = 0. A finite uniform C₂ exists for this fixed M. With X = 0 choose the single entry of T large enough that W at β′ is at least (1+C₂/2)/16 at both vertices.

At t = 0 the zero wave has energy zero and decouples. The normalized difference of the two vertical unit waves has expectation 1−2·2 = −3. On the span of this difference and the zero wave the maximum quotient is zero. Hence λ₂(0) ≤ 0 < β′. The shortcut fails with the old x_G even for a smooth decaying column.

### Equality with all couplings present

Use a finite Hermitian model with four wave labels 0,1,2,3 on an axis perpendicular to k, so D(t) has diagonal (0,1,4,9)+t² Id. Use J = {0,1}, I = {2}, Q = {3}, n = 1 and T = e₀. Wave 0 is decoupled. On waves 1,2,3 take constant projector columns

    p₊ = (1,1,−2η),        p₋ = (u,u,2ζu),        h = diag(1,−1).

Take |t| ≤ d, C₂ = 0, L = d² and use the full vertex kinetic minima for x_G and X_Q. Choose target τ for the centre. Define

    z = 1−η − (1+ζ)u²,
    D₁ = 1−τ+z,    D₂ = 4−τ+z,    c₀ = 9−τ−4η(1−η)−4ζ(1+ζ)u²,
    e = (D₁+D₂−c₀)/2,    f = (D₁+c₀−D₂)/2,    g = (D₂+c₀−D₁)/2.

Use e,f,g > 0 and 0 < τ ≤ ¼. Let v have zero diagonal and upper entries v₁₂ = −e−z, v₁₃ = −f, v₂₃ = −g, with their adjoints below. Here b = 0. At α = τ+L the split lower form on S has diagonal D₁,D₂,c₀ and off-diagonal entries −e,−f,−g. Its form is

    e|j−i|² + f|j−w|² + g|i−w|².

It vanishes on (1,1,1). Both split squares vanish there as well, since the tail amplitudes are −η and ζ times the respective finite amplitudes. This proves directly that the exact lowest level on S and λ₂ are both τ+t². In the finite test

    A = D₂−g²/c₀,     B = −e−fg/c₀,     J entry = D₁−f²/c₀.

All three give the same positive number in magnitude, with B negative. Taking X = A⁻¹B on the active column and zero on wave 0 yields W ≥ 0 with one zero eigenvalue. The other entry is ½−τ. Thus the vertex and interior lower bounds are simultaneously exact. Conjugating by any diagonal unitary fixing wave 0 gives complex phases with the same real T.

**Test and outcome.** Take η = ½, ζ = 1, u = ¾, τ = ⅛, d = ¼. Then (e,f,g) = (1,3,51)/16, c₀ = 54/16, A = 23/96. Raise the requested β′ to τ + δ with δ = 1/10000. With the correct shift subtract δ from each of D₁,D₂,c₀. Using β′ in just one diagonal instead adds L back there. Recompute the exact Schur complement in each case.

| Change at the false target | Active entry of W, rounded | Result |
|---|---:|---|
| None | −0.00030016 | Reject |
| Use β′ in c only | 0.04972328 | Accept |
| Use β′ on I only | 0.04934124 | Accept |
| Use β′ on J only | 0.06219984 | Accept |
| Use β′ throughout | 0.14551198 | Even W ≥ L passes |

The excluded entry also passes the indicated checks. For the last row L = 1/16. These are counterexamples to altered tests, with the correct test rejecting the false level.

I repeated the calculation with rational arithmetic, sampling η, ζ, u, τ in hundredths from [0.01,0.99], [0.50,1.50], [0.50,1.00], [0.01,0.25] and d in {1,2,3,4}/16. Of 11,166 draws, 1,000 had all three weights positive and were retained. In all 1,000 the determinant after tail elimination was exactly zero at the true target. The correct test rejected all 1,000 raised targets. Each single misplaced shift accepted all 1,000. Omitting E also accepted all 1,000. The rational generator used seed 721 and continued with the cases of section 8.

## 14. Old mesh and exact H

In the old local test, at an unraised level one may use the exact J Schur complement with the fixed penalty. With the same old lower blocks across the cell it depends on k only through D_J. A vertex lower bound by the kinetic loss therefore suffices for it. Even varying approximate solves are harmless if they lower bound that same exact complement. In Lemma 7 the lower blocks can vary with k. The claim about losing the affine plus |k|² structure is a statement about the general case. Special constant projectors can retain it.

The variance identity in my opening section gives 3ℓ²/8 for four vertices. For a triangular prism use product weights from the triangle and the height interval. The squared distances add in orthogonal coordinates, giving at most ℓ_triangle²/3 plus height²/4. This explains the old geometry. Multiplication by 1+C₂/2 in the form estimate is the only change to the geometric loss. Sufficiency of a particular mesh still requires successful vertex checks.

**Test and outcome.** On [−d,d] the variance is d²−t² and attains L at the centre. A uniform error e between the exact and approximate operators gives a loss at most e in each eigenvalue by the form inequality and min-max. Thus for the nearby application β′ = ν+β+e is sufficient for exact H before raising to α. If the approximation jumps at wedge faces, pointwise perturbation bounds still work wherever the chosen value has that error bound. One cannot simply use the differentiability argument across a jump. No polynomial is required in Lemma 7. A claim that the exact bound is necessary for the approximate one would be too strong, for example with a loose e. It is the sufficient target for the stated route.

## 15. Combined finite tests

I used direct Hermitian diagonalization of the original finite matrices and of their compressions to an orthonormal basis of S. I retained every Q row in both reference matrices. The comparison at vertices was with α. At interior points I compared both the lowest compressed eigenvalue and the full eigenvalue numbered n+1 with β′. These are direct spectral comparisons, independent of the elimination. Sections 8 and 13 give exact algebraic checks in addition to these numerical ones.

### Construction

I used eight waves in the order (0,0), (1,0), (−1,0), (0,2), (0,−2), (3,0), (−3,0), (0,4). The blocks had sizes 3,2,3. The numerical generator was mt19937_64 with seed 720061. I used a Hermitian eigensolver (ZHEEV) for the reference levels. I used the old x_G, the minimum x on Q as X_Q and the norm of v_QQ as b.

* The 6,000 general cells were 3,000 segments and 3,000 equilateral triangles of radius ρ between 0.003 and 0.193 around displaced centres. In both cases L = ρ², since the variance is ρ² minus squared distance from the centre. The segments were horizontal. The triangles had one radius horizontal.
* The local matrices were zero-diagonal Hermitian with random complex upper entries, except that every fourth used real entries depending on the absolute coordinate differences of the two waves. Three columns had affine amplitudes P₀ + k_x P₁ with real random coefficients times fixed phases exp(−iG·r_j). The Q amplitudes had an extra random scale between 10⁻⁴ and 1. There were 2,000 each with positive, negative and mixed diagonal h. Diagonal h permits both signs and is also the form obtained after an orthogonal change of column coordinates. The exact uniform choice was C₂ = 2 max(0,λ_max(P₁hP₁*)).
* I used n = 1 or 2. Nonzero columns of T were four times columns of a randomly rotated real basis on J. I used the remaining basis columns and the I,Q coordinates to compress H. Ranks ranged from zero to n. At 600 cells apiece I set η = 10⁻⁸, η = 1−10⁻⁸, ζ = 10⁻⁸ or ζ = 10⁸. Other choices varied by vertex. I set a to the lowest eigenvalue of A times a factor between 0.2 and 1. Half the general cases added complex noise of up to 0.01 per real component to A⁻¹B. The rest used the solve itself.
* Two further groups of 300 segments forced small c or small a. Put n = 1, T = 4e₀, centres zero and radius ρ between 0.0001 and 0.0091. With η = ¼ and ζ = 1 put a unit positive projector on (1,0). Couple (−1,0) by a local entry of modulus ε with random phase to (3,0) or (0,2) respectively, with ε between 10⁻⁸ and 10⁻⁴. Put a negative projector on that partner of squared amplitude [x_partner−(1−ρ)²−ε]/2. This sets the relevant split diagonal before the shift to (1−ρ)²+ε. I used a = λ_min(A) and the exact solve. The smallest accepted c was 1.62·10⁻⁸ in the first group and the smallest a was 1.64·10⁻⁸ in the second. Respectively 201 and 221 cases went below 10⁻⁵.

I searched for a passing α by bracketing and 64 bisections, backed off by 10⁻¹²(1+|α|), and rechecked c, A and W at every vertex. No claim of optimality of the search is needed. I also checked the split difference as a full matrix, the two expressions for E and the order between W and the exact J complement with penalty. For the auxiliary comparison of W with the exact complement, direct subtraction gave a smallest eigenvalue below −10⁻⁸ at 31 vertices. The worst was −1.79·10⁻⁸ on matrices of Frobenius norm above 10⁸. I rechecked all 31 with exact rational arithmetic on the stored entries of a, A, B and X, using the lower triangle to specify Hermitian A. I checked positivity by exact elimination on A−a Id and on

    (‖B−AX‖_F²/a) Id + X*B + B*X − X*AX − B*A⁻¹B.

Both matrices were positive definite in every one of the 31 cases. This resolves the subtraction discrepancy for the residual inequality. The primary spectral comparisons below are separate.

### Results and limits

There were 16,200 vertex checks and 85,800 interior points, the centre plus twelve random points per cell. For each cell I took the smallest difference over the indicated points. Each table entry gives the minimum over cells followed by the median over cells.

| Group | Vertex min on S minus α | Interior min on S minus β′ | Interior λ_{n+1} minus β′ |
|---|---:|---:|---:|
| General, 6,000 | 0.00072534 / 0.18483 | 0.0024024 / 0.24178 | 0.0037767 / 0.64049 |
| Small c, 300 | 6.21·10⁻⁹ / 7.19·10⁻⁷ | 4.95·10⁻⁶ / 0.00072172 | 4.95·10⁻⁶ / 0.00072172 |
| Small a, 300 | 6.28·10⁻⁹ / 5.23·10⁻⁷ | 3.57·10⁻⁶ / 0.00089398 | 3.57·10⁻⁶ / 0.00089398 |

No primary difference was negative. The median over general cells of the least vertex eigenvalue of W was 1.68·10⁻¹². Some extreme parameters gave very loose certificates, with excesses as large as 1.36·10⁸. A nearly singular W alone gives little evidence of a close spectral comparison. The rational tests attain equality, and their deliberately weakened variants fail on known false levels.

The finite random Hermitian tests exercise the block argument under weaker structural restrictions than lattice convolution and Gaussian projectors. They do not check an infinite tail by sampling. The infinite-space conclusion rests on sections 1–9. I did not verify cell-specific numerical bounds on the projector tails, on C₂ or on the polynomial error e_P, or any implementation. None is supplied as a checked input to this lemma in the two notes.
