# Plan: a direct strip bound with S = 1 − 2P

Written 2026-12-29, before any strip, grid or cost was computed with it. Changes go at the end, dated.

## Question
Lemma 1 of `notes/rhf-kgrid-3d.md`, (5)', proves a strip |Im k| ≤ η in which H(k) keeps its gap. For argon it gives about a fifth of what S = sgn(H − mu) could give
(`notes/nonlocal-scoping.md`). Does S = 1 − 2XX*, with trial vectors X, give more, with a complete proof, and what does that do to the cost of fcc argon and hcp helium?

## Statement to be proven
k0 is a grid point, X holds N orthonormal trial vectors, P = XX*, Q = 1 − P, S = Q − P, Λ = X*H(k0)X. ζ = x + iy with |x| ≤ h (covering radius of the grid)
and |y| ≤ η. G_j is the derivative of H(k) in k_j at k0: 2D_j, plus that of V_nl. R(ζ) is what is left of V_nl after first order. C is the density error.
Given: (3)' at k0, ⟨y, H(k0) y⟩ ≥ nu |y|² for y ⊥ ran X from (7N), and Λ < mu < nu. Claim: Re S(H(k0+ζ) + C − z) > 0 for all z with Re z = mu if

- on Q the form is at least K = α0 + α1 |k0+G|² > 0, with (3)' mixed in by a weight σ to pay for the real shift, for R and for C;
- on P: P0 = mu − Λ + η² − h² − (R and C on X) is positive;
- h sup_e ‖P0^(−1/2) X*(e·G)X P0^(−1/2)‖ + η² sup_e ‖K^(−1/2) Q (e·G) X P0^(−1/2)‖² < 1, e over real unit vectors, and the same with η = 0.

Then exactly N levels have Re < mu. mu may depend on k0. The residual PHQ should drop out: S H + H S has no P-Q block.

The sup over e is bounded by the largest value at the vertices of a polytope that contains the unit ball: a norm is convex in e. That is one N × N norm per vertex.

## Real shifts
The cost uses the grid points as centres and nothing else: x is paid with (3)' and |x| ≤ h. Counts at extra centres are not used.

## What is computed
1. Tests. The bound against direct eigenvalues of H(k0+ζ) (the largest η with N levels below mu for all smaller ζ sampled) on random matrices, on helium at a few k, and
   on argon's projectors at a low cutoff, with real parts, and with h also indefinite. One test with the sign of η² on Q turned round, or the real shift dropped, which must be caught.
2. Estimates. X, Λ and G X from ground states at 200 Ry (helium) and 80 Ry (argon), 4×4×4 grid as before. The files with them are gone from `cache/`, so they are computed again
   by the same commands; the levels must agree with the stored ones to 1e-5 Ry. The strip is the smallest over the k-points of that grid and a few others.
3. Old and new strip in the same formulas (7)', (8)', (11)'. Lemma 2 is kept as it is, with its own (a, b) and the larger s² = h² + η², and mu the largest one used.
   Its constants grow, and that is in the cost. alpha at the grid points is unchanged.

## Low, central, high
As before, so that they compare:
- fcc helium: the certificate's constants, one value. Control: the old bound must give strip 0.0711, m = 38.
- hcp helium: `../rhfhcp/estimate.py verdict`: time, (6N) width, c_w and mismatch as there.
- fcc argon: `../rhfnonlocal/estimate.py grids`: nu 0 / 0.01 / 0.02 Ry below band 5, b raised by 0 / 1 / 5%, half / once / twice the time, loss none / as found / as found.
- nu is one number for all k0, as in the earlier estimates; nu per k0 is reported as a variant and is not the headline.
- Slopes of V_nl: kinetic and nonlocal part bounded one by one is the headline. The joint slope 1/√u, sampled only, is a variant. High raises the constant of R by a half.
- Times per k are those of the notes. The machine is shared at present, so nothing is timed again.

## Rule
**Go for a crystal only if the central estimate for a width of 1e-3 Ry per cell is at most 20 CPU h** and it rests on proven lemmas or on ones named as open.
If the proof breaks and cannot be repaired, no estimate is made and the note says why.

## What we expect
S = sgn(H − mu) allows 0.142 at Γ of argon for imaginary shifts, against 0.027 for (5)'. A grid of 42³ would be 20 CPU h. We expect a strip of 0.05 to 0.09 at that grid, so an outcome near the
limit; for helium a smaller gain, since its trial vector is flat and its gap wide. The part most likely to go wrong is the sup over e with four levels, and R.

## Changes
All made on 2026-12-29. The bound itself, the inputs and the rule are unchanged.

- **Search of the parameters, after a first table of argon at m = 42 had been seen.** The search over six free parameters got stuck where the condition fails: at Γ it returned a strip of 0 where
  0.032 exists. Now mu, α₁ and one kinetic energy are searched and the others follow in closed form. Every choice of parameters is valid, so this can only find more of the strip that the lemma gives.
- The table of the constants of V_nl over u goes to 64 Ry instead of 32.
- The B part of the width is optimised at the k0 with the smallest strip and then evaluated at all k0.
- Levels of the recomputed argon ground state against the stored ones at Γ, X and L: largest difference 1.02e-5 Ry, a hair above the 1e-5 asked for, and the same as in the earlier comparison.
- Outcome against the expectation: at m = 42 the smallest strip of argon is 0.035, below the 0.05 to 0.09 we expected, because of the real shift. Helium gained more than we expected.

**Later on 2026-12-29, after an independent reading of the proof.** The rule and the inputs are unchanged. The lemma now asks for a bounded C; its inequalities are the same.

- d1 and r are taken at the next smaller tabulated u. Linear interpolation in log u can fall below the true value. A 2 x 2 example in the tests passes with the old table and has its level above mu.
- The box of Lemma 2 is now derived from the strip pair, with d1 and r. The sampled slope at complex zeta (assumption (A)) is gone.
- The energy needs one mu for all k0 at v = 0, which this plan had missed. `estimate.py` now returns no estimate where there is none. New command `grid`: the test at every orbit of a grid.
- Joint slope: still a variant only, and now named as leaving out a cost that is not proven.
- Outcome: one mu exists at every k-point looked at: the whole grid for helium (hcp: 364 orbits, K and H), 17 k-points for argon. All grids and hours are as before: 0.48, 3.9 and 40 CPU h central. hcp helium stays go, argon stays no-go.
