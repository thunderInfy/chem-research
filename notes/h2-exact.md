# A proven energy interval for H2 at R = 7/5

For two electrons and two fixed protons at the distance R = 7/5 bohr, Coulomb forces only, 1/R included, the lowest level E₀ satisfies

    −1.174517191 ≤ E₀ ≤ −1.174475425 hartree      (width 0.0418 mHa).

`src/chemcert/twoel/h2_check.py` proves both ends from `certificates/h2-depth-R1.4.json` beside it in 17 s of CPU time. The certificate holds 138 James-Coolidge functions with rational coefficients and a certificate for H2+. The bounds and the quantities in the table are computed in that run; none of them is read from the file. The run time, the values from the literature, the test results and the numbers marked [estimate] do not come from it.

| quantity | value | quantity | value |
|---|---|---|---|
| E = ⟨u,Hu⟩/⟨u,u⟩ | −1.1744754256142 | N = ⟨u,u⟩ | 10.1490364887482 |
| τ = ∫r12 \|(H−E)u\|²/⟨u,u⟩ | 5.56488045283e-6 | J = N/(4π²h⁶), h = R/2 | 2.1851277738639 |
| e₀, below H without 1/r12 | −1.8542527954 | ρ, below the second level | −1.0699835406 |

    uv run python -m chemcert.twoel.h2_check src/chemcert/twoel/certificates/h2-depth-R1.4.json

**An earlier certificate**, `h2-R1.4.json` with 78 functions, gives the wider interval −1.174714099 ≤ E₀ ≤ −1.174473699 with the same program (E = −1.1744736996219, τ = 3.20402717152e-5). Until 2026-12-31 this was the interval stated here.
Its upper end is still the one that the proofs for the [well depth](h2-well-depth.md) and the [bond length](h2-bond-length.md) use; these results are unchanged. The certificate of 138 functions was made for the lower bound in the well depth. It is in the format h2-2 with s = 1, so it is about the same H.

Far sharper energies exist, without a proven error: −1.174475714220(1) (Sims and Hagstrom, J. Chem. Phys. 124, 094101, 2006). It lies in the interval, 0.29 µHa below the upper end. Almost all of the width comes from the lower bound.
**The interval is for this model at this one R.** It is not a dissociation energy, not a reaction energy and not an error bar for an experiment.

The proof follows the order of the code.

## 1. Notation

x = (r_A + r_B)/R, y = (r_A − r_B)/R, D = x² − y² for each electron; ρ₁₂ = r12/h; w = √((x₁²−1)(1−y₁²)(x₂²−1)(1−y₂²)), V = w²; φ the angle between the electrons around the axis; B = 2a; L = log((x₁+1)/(x₁−1)); ^(m) the m-th derivative.

## 2. The trial function and Hu (`trial`, `hamiltonian`)

u = e^(−a(x₁+x₂)) U, U a sum of c (x₁^m x₂^n y₁^j y₂^k + x₂^m x₁^n y₂^j y₁^k) r12^p with integers m, n, j, k, p ≥ 0 and a ≥ 1/3. `read` refuses anything else.

**u is in the domain of H, and Hu is the pointwise function.** H is self-adjoint on H²(R⁶) (Kato, Trans. AMS 70, 195, 1951). u is a smooth function of the five distances r_iX, r12 times an exponential decaying in both electrons. A distance is smooth where it is not zero, so u is smooth off the closed set Z where some distance vanishes; the axis between the nuclei needs no care.
First derivatives of a distance are bounded and second ones are at most C/distance, so off Z

    |∇u| ≤ C e^(−b(|r₁|+|r₂|)),      |∂∂u| ≤ C (1 + Σ 1/r_iX + 1/r12) e^(−b(|r₁|+|r₂|)).

Each term of the second bound is square integrable, since 1/r² is locally integrable in three dimensions; the terms are added, not multiplied, so points where several distances vanish do no harm. No derivative hides on Z: multiply a test function by a cutoff that vanishes within ε of Z and has gradient ≤ C/ε. Z has codimension 3, so the extra terms are at most (C/ε)·ε³ → 0, for u and for ∇u.
So u ∈ H², and Hu is the pointwise expression almost everywhere. The same bounds make τ finite. ∎

**Formula.** For g(r₁) r12^p, with r₁₂ = r₁ − r₂: ∇₁²(g ρ₁₂^p) = ρ₁₂^p ∇²g + ρ₁₂^(p−2) [2p h⁻² r₁₂·∇g + p(p+1) h⁻² g], and with 1/r_A + 1/r_B = 2x/(hD),

    h² D₁ ∇²g = ∂ₓ(x₁²−1)∂ₓg + ∂_y(1−y₁²)∂_y g.

*Mixed term.* α = x + y and β = x − y are the distances to the nuclei in units of h, and α₁β₁ = D₁. The law of cosines in the triangle electron 1, electron 2, nucleus A gives r₁₂·∇₁α₁ = (α₁² − α₂² + ρ₁₂²)/(2α₁); likewise for β. Half the sum and half the difference are

    2D₁ r₁₂·∇x₁ = x₁(D₁ − x₂² − y₂² + ρ₁₂²) + 2y₁x₂y₂,      2D₁ r₁₂·∇y₁ = y₁(D₁ + x₂² + y₂² − ρ₁₂²) − 2x₁x₂y₂.

So Hu = e^(−a(x₁+x₂)) (P/D₁ + P′/D₂): P is electron 1's part with half of 1/R + 1/r12, a sum of polynomials times ρ₁₂^q, q ≥ −1 (for p = 1 the term p − 2 = −1, for p = 0 none), and P′ is P with the electrons exchanged.

## 3. The angle and Neumann's series (`modes`, `kappa`)

ρ₁₂² = S − 2w cos φ. Hence ρ₁₂² Σ H_m w^m cos mφ is again such a sum: H_m goes to m with factor S, to m+1 with −1 (−2 if m = 0), to m−1 with −V. Applying this repeatedly turns even powers into Σ H_m w^m cos mφ, whose average is H₀, and odd ones into Σ H_m w^m cos mφ/ρ₁₂. For the latter

    ⟨cos mφ/ρ₁₂⟩ = Σ_{n≥m} κ w^m P_n^(m)(x_<) Q_n^(m)(x_>) P_n^(m)(y₁) P_n^(m)(y₂),   κ = (−1)^m (2n+1) [(n−m)!/(n+m)!]²,

for x₁ ≠ x₂, uniformly in y₁, y₂. The proof is in section 2 of [`h2-integrals.md`](h2-integrals.md), the textbook facts it uses are proved in its section 7. We went through it again for this note and closed one gap: that c(x), the projection on one n, is continuous at x = x₂.

## 4. Exchange of sum and integral

An integral over space is 4π²h⁶ ∫dx₁dy₁dx₂dy₂ ⟨F⟩ e^(−B(x₁+x₂)), F including D₁D₂. By exchange symmetry (`integrands`) 1/D₂ never occurs: |Hu|² D₁D₂ integrates like 2P²D₂/D₁ + 2PP′. We do **not** sum the series under the full integral. The steps are:

1. *Absolute integrability of F before the series is used*, with 1/D₁, 1/ρ₁₂ and the infinite range together. In space each term is at most C e^(−b|r₁|−b|r₂|)(1/D₁ + 1/D₁²)(1+1/ρ₁₂)/D₂. As 1/(D₂ρ₁₂) ≤ ½(1/D₂² + 1/ρ₁₂²), the r₂ integral is bounded uniformly in r₁; the r₁ integral is then finite, 1/D₁² being locally integrable.
2. *Fubini*: φ, y₂, y₁ are integrated at fixed x₁ ≠ x₂, both > 1. The set x₁ = x₂ has measure zero and is left out, because the convergence argument does not apply there. (The kernel is infinite there only if y₁ = y₂ too.)
3. *There the series converges uniformly* in y₁, y₂ and 1/D₁ ≤ 1/(x₁²−1), so it may be integrated term by term. The y₂ integral, m times by parts, is P_n against a polynomial of degree m + d. **It vanishes for n > m + d**, with d the degree in y₂, whatever x₁, x₂. The code stops there.
4. *The finitely many terms left* are each at most polynomial·(1+L(x₁))(1+L(x_>))e^(−B(x₁+x₂)), integrable, so they may be integrated singly and added in any order.

## 5. One electron at a time (`radial`, `first`, `tail`, `second`, `collect`)

**y₁.** For even f, ∫f/(x²−y²)dy = f(x)L/x − ∫(f(x)−f(y))/(x²−y²)dy, the last one a polynomial. The code raises an error on an odd power.
**Q_n.** From Q_n = ½∫P_n(v)/(x−v)dv: Q_n = P_nL/2 − W₀, W₀ = ½∫(P_n(x)−P_n(v))/(x−v)dv. With L′ = −2/(x²−1), (x²−1)^m Q_n^(m) = pL/2 − W_m, where p = (x²−1)^m P_n^(m) and W_{j+1} = (x²−1)^j P_n^(j) + (x²−1)W_j′ − 2jxW_j.
**x₂.** Let g, k be the polynomials with ∫_x^∞ s^c p e^(−Bs)ds = e^(−Bx)g(x), and the same for W_m and k. Then the parts x₂ < x₁ and x₂ > x₁ give, after one integration by parts of the terms with L,

    ∫₁^∞ x₂^c p(x_<)(pL/2 − W_m)(x_>) e^(−Bx₂)dx₂ = e^(−B)g(1)[p(L − E₁(Bt))/2 − W_m] + e^B g(−1) p E₁(B(t+2))/2 + e^(−Bx₁)[W_m g + p(r/2 − k)],

t = x₁ − 1, and e^(−Bx)r(x) = ∫_x^∞[(g(s)−g(−1))/(s+1) − (g(s)−g(1))/(s−1)]e^(−Bs)ds. The terms gL cancel.
**Result.** All n, m and powers are added exactly, over the rationals. Each integral is

    e^(2B) I = ∫₀^∞ e^(−Bt)/(1+t) · Σ_f (c₀,f + c₁,f L) f(t) dt,   f ∈ {L − E₁(Bt), 1, e^(2B)E₁(B(t+2)), e^(−Bt)}      (*)

with eight polynomials c. The factor e^(2B) cancels in E and τ.

## 6. The last integral (`ends`, `enclose`)

With t = e^(−s), `acb.integral` covers e^(−110) ≤ t ≤ e⁵. If it asks for a holomorphic function, the code answers only when Re t > 0 is certain on the whole ball, else "not a number". For Re t > 0 the arguments 2+t, Bt and B(t+2) stay off the cuts of log and E₁, and 1+t ≠ 0. L is computed as log(2+t) + s, holomorphic there and equal to log(1+2/t) for real s.

Let σ(t) = Σσ_i t^i, σ_i the sum of |coefficient of t^i| over the eight polynomials.
**Near 0**: if B ≥ 2/3, δ ≤ 1 and Bδ ≤ 1, the part below δ is at most σ(δ)δ[(log(3/δ)+1)²+1]. Put ℓ = log(3/t) > 1. L = log((2+t)/t) ≤ ℓ. E₁(z) ≤ e^(−z)log(1+1/z) gives 0 ≤ E₁(Bt) ≤ log(2/(Bt)) ≤ ℓ. The third function is at most 1/(B(t+2)) ≤ 3/4, the others at most 1. So the sum is at most σ(δ)ℓ², and ∫₀^δ ℓ²dt = δ[(log(3/δ)+1)²+1].
**Far**: if T ≥ 2 and BT ≥ 1, the part above T is at most ∫_T^∞σ(t)e^(−Bt)dt, which is elementary: L ≤ 2/t ≤ 1, E₁(Bt) ≤ 1/(Bt) ≤ 1, and both are positive; the other functions are at most 1.
The code checks all five hypotheses in balls, adds both bounds to the radius, and stops with an error if a ball is not finite.

## 7. The bounds (`energy_and_tau`, `weighted_bound`, `report`)

**Symmetry class.** S is the set of functions unchanged by exchange of the electrons and even under inversion of both at the midpoint. `trial` symmetrises, inversion maps y to −y, and `read` refuses j + k odd; so u ∈ S.
*E₀ belongs to S.* Below, E < ρ ≤ 1/R + g_L − 1/2 with g_L a lower bound of the H2+ level. H ≥ H₀ = H − 1/r12, and the essential spectrum of H₀ starts no lower than 1/R + g_L. So by min-max (Reed and Simon, *Methods of Modern Mathematical Physics* IV, 1978, section XIII.1) E₀ ≤ E is an isolated eigenvalue. Its eigenfunction is unique and can be taken positive (same book, section XIII.12). Exchange and inversion give a positive eigenfunction again, hence the same one.
It is symmetric in space, so with a singlet spin function it is also the ground state for electrons as fermions.

**e₀ and ρ** come from `h2plus_check.py`, run on the enclosed certificate; its R must equal ours. [`h2plus-exact.md`](h2plus-exact.md) proves H₀ ≥ e₀ and that the second level of H₀ *in S* is at least ρ. As H ≥ H₀, the same holds for H in S. On the full space the statement about the second level is false for H₀: its level 1σg1σu, near −1.18, lies below ρ; it is odd in total, so not in S. This is no counterexample for H. It means that the argument gives no such bound for H on the full space, and we claim none.

**Upper bound**: E₀ ≤ E, the variational principle.
**Lower bound.** With a = E − e₀, ν = ρ − e₀ and 0 < a < ν,

    E₀ ≥ e₀ + a²(ν − a)/(a(ν − a) + ντ).

Proof: section 2 of [`two-electron-scoping.md`](two-electron-scoping.md). Its hypotheses are u ∈ S in the domain (section 2 here), H − e₀ ≥ 1/r12 (from H₀ ≥ e₀), τ < ∞ and E < ρ.
*Why balls may be inserted.* e₀ and ρ are exact rationals. The true E and τ of this u are single numbers inside their balls. The theorem is applied to them; ball arithmetic encloses the value of the formula at them, so the lower end of the result is a bound. No monotonicity is used. `a > 0` and `a < nu` are true for balls only if they hold for all numbers in them; otherwise the answer is UNKNOWN. Likewise J > 0 must be certain before anything is divided by it.
Printed numbers are rounded outwards, e₀ and ρ down.
**Format h2-2** has a field s, 0 < s ≤ 1, and the repulsion s/r12 in H. The lower bound then has τ/s in place of τ (proof: P5 in [`h2-well-depth.md`](h2-well-depth.md)), and for s < 1 there is no upper bound. With s = 1 it is this proof.

Exit codes: 0 proven, 1 UNKNOWN, 2 refused, 3 internal error. The report is complete before anything is printed; only code 0 comes with an interval.

## 8. What is trusted

- This proof, the three notes it refers to in the sections named, and the textbook theorems cited (Kato, min-max, positivity of the ground state, spectral theorem).
- `h2_check.py`, `h2plus_check.py`, `chemcert.source` (exit codes and escaped text), Python with `json` and `fractions`.
- python-flint and in FLINT: `acb.integral`, `acb.expint` (E₁), `log`, `exp`, `arb.pi`, ball arithmetic and comparisons, evaluation of `acb_poly` and `arb_poly`, `mid_rad_10exp`; exact arithmetic of `fmpq`, `fmpq_poly`, `fmpq_mpoly`.
- For `acb.integral`: that the ball is right even if the integration stopped early. The checker sets a limit of 10⁶ evaluations and makes no separate test whether it was reached.
  FLINT documents that `acb_calc_integrate` returns a valid enclosure also when it reports no convergence ([documentation](https://flintlib.org/doc/acb_calc.html), entry `acb_calc_integrate`, read for version 3.7.0-dev; we use 3.6.0). In the [source of 3.6.0](https://raw.githubusercontent.com/flintlib/flint/v3.6.0/src/acb_calc/integrate.c) the pieces not yet done then enter with their simple enclosure, length times the range of the integrand. So a missed tolerance only gives a wider ball, and a wider interval or UNKNOWN.
  python-flint 0.9.0 does not pass the report on: `acb.integral` drops the return value ([source](https://raw.githubusercontent.com/flintlib/python-flint/0.9.0/src/flint/types/acb.pyx), `integral` and `acb_calc_func_callback`). If the integrand raises TypeError or ValueError, the callback stores it, gives FLINT "not a number", and `integral` raises it again at the end. Other exceptions are not caught there.
  Seen by us [tested], which is no proof: a finite result that missed the tolerance contained the exact value (one integrand; in the test file). By hand, not in the test file: TypeError and ValueError came back as they were; five other kinds of exception ended in a SystemError, never in a result; "not a number" at every evaluation, or from some evaluation on, gave a result that is not finite. On such a result the checker stops with an error (section 6).

Not trusted: the certificate, `h2_find.py`, `h2_vectors.py`, `h2_neumann.py`.

## 9. Tests, and which error each one finds (`tests/test_h2_check.py`)

| test | reference | sharpness |
|---|---|---|
| H | Hu against Cartesian gradients at 200 points, also with r12² and r12³ | 1e-7 |
| P, P/D | ∫∇²ψ/\|r−r′\| = −4πψ(r′) with ψ ~ cos mφ, m = 0 to 3 added; weight 1 (P) and 1/D₁ (P/D); no formula of sections 3 to 5 | 1e-9 |
| S | J, E, τ of four functions, by sampling in Cartesian coordinates | 0.8%, 0.2%, 1% |
| 0 | 1/r12 switched off, product of two H2+ vectors: E = 2e + 1/R exactly, variance 2v by quadrature in x, y | exact; 1e-9 |
| I | exchange of the electrons; D₁/D₁ = 1; P → P + D₁K, K odd | balls overlap, radius below 1e-8 |
| E | quadrature stopped early at either end: the ball must still contain the integral | exact |
| B | two-level model in which the bound is attained; E outside (e₀, ρ) | 1e-12 |
| R | printed bound against the formula; literature energy inside; e₀, ρ against stored H2+ levels | 1e-8 |

Also: r12·e^(−x₁−x₂) has J = (38857/2250)e^(−4), by hand; both certificates, of 78 and of 138 functions; `acb.integral` stopped after one evaluation (finite, too wide, exact value inside); one coefficient of a 9-function vector changed by 1% (valid, wider); energy above ρ (UNKNOWN); 37 malformed certificates. For the 78 functions, E and τ also agree with `h2_neumann.py`, which shares our formulas and is no independent check of them. For the 138 functions, N, E and τ are compared with the numbers that a language model computed from the vector with its own programs (section 10).

| error put into a copy | noticed by | error put into a copy | noticed by |
|---|---|---|---|
| κ without its sign | P, P/D, S | τ without r12 | S, 0, I, R |
| κ without the square | P, P/D, S | 1/R missing | H, S, 0, R |
| m = 1 missing | P, P/D, S | mixed term of r12 missing | H, S, R |
| m = 3 missing | P, P/D | ρ too high by 1e-4 | **R, stored levels only** |
| series one n short | P/D | e₀ too high by 1e-4 | **R, stored levels only** |
| third function of (*) dropped | P, I | E < ρ not required | B |
| end bounds not added | E | | |

*Weak spots.* Sampling misses the loss of m = 3, of one n and of the third function: it would show an error common to proof and code only from about 1% of τ. The tests P are sharp but see 1/ρ₁₂ for one family of integrands, all m at once. An excess of e₀ or ρ smaller than the rounding of the stored levels (about 1e-8) is caught by nothing here.

## 10. Limits

- One R, one state. This interval is for R = 7/5 only; another R needs another certificate, with its own H2+ part. The proof does not change. For fourteen more distances there are certificates that serve the bound for all R: [`h2-well-depth.md`](h2-well-depth.md).
- With ρ at the true second level the width would be about three times smaller [estimate]. A lower ρ is the price of an elementary proof.
- The proof was written by the authors of the code. A language model that saw only the checker, the certificate of 78 functions and the notes has read them. It found the interval justified and several statements too broad or incomplete; these are corrected here (2026-12-30). What it did not check is in [`claims.md`](claims.md#ground-state-of-h2-at-one-distance).
- For the certificate of 138 functions, the one behind the interval above, another language model computed N, E, τ and the two H2+ levels from the vector with its own programs, without our values, programs or notes ([`h2_vectors_blind`](../experiments/h2_vectors_blind/README.md)). Its numbers lie in our enclosures, and its lower bound, rounded down, is ours. It was given the formula of section 7 and did not check the proof or read the program. It also used FLINT, and it computed τ by one route only.
- H2 is the easy case: the series stops and one integration remains because there are two centres and two electrons. This reduction of the integrals uses prolate coordinates, and we have none for a third centre. The weighted inequality of section 7 is more general: it holds wherever its hypotheses do.
