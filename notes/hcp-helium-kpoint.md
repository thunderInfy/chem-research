# hcp helium: (3)' at k = 0 and three k-points, for real

**The full run is not within the limit: 22 CPU h in the central case, limit 20, at a width of 9.7e-4 Ry per cell** [estimate]. That is the band "between 20 and 100",
just inside it. **The low case, 18.3 CPU h, is on the other side of the limit.** The high case is 39 CPU h. The screening had said 14 (5.9 to 29).
**The limit lies within the scatter of the timing:** the same three k-points, timed again after the verdict, would give 19.96 CPU h. The first measurement counts; read the result as
"about 20", not as a clear no.

| Criterion, fixed before | Result |
|---|---|
| 1. (3)' proven for the values of a needed, ≤ 3 CPU h, < 6 GB | **met**: a = 0.3 and 0.7, together 215 CPU s, 1.41 GB [checked] |
| 2. All three k-points proven | **met**: exactly 2 levels each, sums to 2.1e-7 Ry or better [checked] |
| 3. Central estimate ≤ 20 CPU h at a width ≤ 1e-3 Ry | **not met**: 21.9 CPU h; the width, 9.66e-4, is within [estimate] |

The proofs work, also for bands that really couple. What broke the estimate is the time per k-point: 37.6 CPU s on average, where the screening had 24.
Nothing here is an energy, a Brillouin-zone integral or a certificate. It is a model: no exchange or correlation, a pseudopotential, V_0 = 0.

Labels: [proven] on paper; [checked] by the checker in exact and ball arithmetic; [tested] against floats; [estimate]. Primed equations are those of
[`rhf-kgrid-3d.md`](rhf-kgrid-3d.md), plain ones of [`rhf-local-psp.md`](rhf-local-psp.md), (6N), (8N) of [`rhf-block-kpoint.md`](rhf-block-kpoint.md).
Energies in Ry, lengths in bohr, u = 4π²/27.38 = 1.44187 Ry. Plan, parameters and dated changes: [`PLAN.md`](../experiments/rhfhcp/PLAN.md). Output of the runs: [`log.txt`](../experiments/rhfhcp/log.txt).

## What is proven, given what

For the operator H = −∇² + W with W = V^c + V_rho of the density in `rho.json`: (3)' for two values of a, and at each of three k-points exactly two levels below 0.625 Ry, none in
(−0.083, 0.625), and an enclosure of their sum. This rests on (6N) and (8N) of the block note, the argument for (3)' below, the checker `kpoint.py` with the parts it imports, and on FLINT, numpy's
integer arithmetic and Python's integers. No proof is formally verified. The trial vectors and all weights are inputs: a bad one can only cause a refusal or a wide
enclosure. The density is an input of another kind: it defines the operator, and another density gives a valid enclosure for another operator (controls 6 and 7). The cut tail of V is bounded but not contained in W; it belongs to the energy and enters the width there.

## The lattice [proven]

|K|²/u = 4/3 (x² + xy + y²) + 3/8 z² for K = G + j/m, G any integer triple. If 12 | m and 12 | j, then t = m²|K|²/u = 6 (32 (p² + pq + q²) + 9r²) with (p, q, r) = (mG + j)/12
is an integer. We checked the formula of the task again: it is right. For the grid 41 × 41 × 24, m = 11808.

Where the older code assumed something cubic, and what happens now:

- **Completeness of a wave list.** The box follows from x² + xy + y² ≥ ¾x². The number of waves is counted separately, by integer square roots along each line of l, and must equal the length of the list.
- **Overflow.** |p|, |q|, |r| ≤ x gives t ≤ 630x². The checker requires this to be below 2^62.
- **Parity.** None: all integer triples are reciprocal lattice vectors.
- **Volume.** Ω = √2 · 27.38^{3/2} = 202.61, as a ball.
- **The kinetic term in H X.** `products` of the block checker adds the cubic |K|². Our copy of the module subtracts it and adds t, exactly.
- **Structure factor.** S = 2cos(2π(4h + 8k + 3l)/12) = x + y√3 with integers x, y from a table of twelve entries. √3 is a ball. V, unlike before, has coefficients of both signs.
- **Symmetry.** 24 operations, some with the sign (−1)^l. Where two of them disagree in sign the coefficient is forced to 0; the checker requires S = 0 there and refuses a density that is not 0.
- **Tail of V, (2).** The bound for one atom needs the covering radius c. Here c² = u(4/9 + 3/32) = u · 155/288 < 5u/4, so the older constant is valid. It does not depend on Ω, and |S| ≤ 2 gives a factor 2.

**Why the other imports are allowed.** `block.positive`, `check`, `ritz`, `Box` and the Cholesky step read a lattice only through t, the list and the differences G − G'. The proofs of
(6N) and (8N) use that W is a bounded real even function and that T is diagonal and grows with |K|, nothing cubic. `q.Potential.v` is the formula for one atom and takes our Ω. (3)' goes from k = 0 to every k by the diamagnetic
inequality, for any lattice.

**The operator [checked]:** |G|² ≤ 711u (about 32.0 bohr⁻¹), 112,322 coefficients in 5412 orbits, Σ|W_G| about 35.5 Ry, cut tail τ ≤ 1.25e-6 Ry. The checker computes with W_rat, whose coefficients are rational; ‖W − W_rat‖ ≤ δ ≤ 2.14e-9 Ry.
Our own density: self-consistent at 225 Ry, then four damped steps at 699 Ry; the last mismatch |rho~ − rho| is 1.8e-5 [estimate].

## (3)' at k = 0

**The proof that the estimate had in mind fails.** That was one Schur complement with W ≥ −35.5 Ry on the far waves, and n ≈ 4500. In floats [tested], a = 0.7 is still short by 1.6 Ry at a cutoff of 110 Ry
(n = 3971), and a = 0.3 by 0.06 Ry at 80 Ry (n = 2491). We did not look for the cutoff at which it would work. Instead [proven], with W_rat in the place of W in steps 1 to 3:

1. **Far waves.** On Q = {|K|² > E}, for any weights p > 0, 2|q_K q_K'| ≤ |q_K|² p_K'/p_K + |q_K'|² p_K/p_K' gives W_QQ ≥ −diag(r), r_K = Σ_{K' ∈ Q} |W_{K−K'}| p_K'/p_K. With p falling like a power of |K| this r is large only
   for large |K|, where the kinetic energy pays for it. So (1 − a)|K|² + W ≥ α|K|² − β on Q. Waves beyond the list are covered by one bound that holds for all of them.
2. **Count.** With this in the place of (3)', the unchanged `positive` shows (1 − a)T + W + c'XXᵀ ≥ ν' in the full space. X are two trial columns, meant to approximate the two lowest states.
   So (1 − a)T + W is ≥ ν' on the complement of X, and its level 3 is ≥ ν'. X need not be orthonormal: the complement is taken in L², with the Gram matrix Γ = X*X. That level 2 lies below ν' is not proven and not needed; the three k-points below do have that extra test.
3. **Temple.** Let f be a proven lower bound of the lowest Ritz value, R the residual block and ρ² = Tr Γ⁻¹R*R. On the norms of the two components, in ran X and in the complement, the form is at least that of the 2 × 2 matrix (f, −ρ; −ρ, ν').
   If f < ν', which the checker requires, the lowest level is ≥ f − ρ²/(ν' − f).

δ enters once, at the end: b = −(f − ρ²/(ν' − f)) + δ.

| a | b proven | b used | level in floats | Temple term ≤ | n / far waves | margin of the matrix ≥ | CPU s | peak | load |
|---|---|---|---|---|---|---|---|---|---|
| 0.3 | 1.163320 | 1.17 | −1.163167 | 0.000153 | 893 / 31,786 | 0.486 | 65 | 0.82 GB | 6.2 |
| 0.7 | 5.756866 | 5.77 | −5.754147 | 0.00272 | 1653 / 31,026 | 0.439 | 149 | 1.41 GB | 5.7 |

In both tables the margin, in Ry, is that of the finite Schur matrix, not a distance in the spectrum.

Growth: for 1.85 times as many waves the matrix part takes 3.1 times as long (39 and 119 s), about n^1.8, and memory grows 1.7 times. The small size that was to show this first was refused at E = 14u and at 20u, before any matrix was
made: the bound of step 1 is not above ν' there.

**Two values of a are enough:** 3e-6 Ry more width than with six, on the same grid (9.446e-4 against 9.416e-4 in the estimator of the screening) [estimate].

## Three k-points [checked]

| k | sum of the 2 levels in | width | top Ritz value ≤ | margin of the matrix ≥ | CPU s: solve, density, (6N), (8N), all | load |
|---|---|---|---|---|---|---|
| Γ | [−0.4719440361, −0.4719438677] | 1.69e-7 | −0.1412688 | 0.00970 | 8.0, 4.6, 16.0, 3.8, **32.3** | 5.2 |
| (10/41, 10/41, 0) | [−0.2432208392, −0.2432206302] | 2.09e-7 | −0.0838764 | 0.0884 | 14.1, 7.8, 18.7, 3.8, **44.4** | 5.7 |
| (13/41, 7/41, 5/24) | [−0.2420578527, −0.2420576499] | 2.03e-7 | −0.0923783 | 0.0824 | 11.0, 5.0, 16.3, 3.8, **36.1** | 5.4 |

n = 312 or 313, E = 14u, F = 208u, trial vectors up to 699 Ry; (6N) used a = 0.3, (8N) a = 0.7. Peak memory 0.67 GB. (10/41, 10/41, 0) is the grid point nearest to (1/4, 1/4, 0).

**Timed again**, with other work of ours running part of the time (load 9.0, 7.2, 6.1): 32.4, 34.6 and 35.7 CPU s, mean 34.2, with the same enclosures. The second point fell from 44.4 to 34.6, in all parts but (8N), so its first time was
probably disturbed by the machine.

## Checks of the checker

**DFTK at the same W [tested].** DFTK 0.8.2 got our coefficients of W and used its own lattice, kinetic energy, plane waves and solver.

| Sum of 2 levels | Γ | (10,10,0) | (13,7,5) |
|---|---|---|---|
| 700 Ry | −0.47194387228 | −0.24322063472 | −0.24205765459 |
| 900 Ry | −0.47194389188 | −0.24322065840 | −0.24205767832 |

All six lie in the enclosures. In exact arithmetic the sums only fall with the cutoff. From 700 to 900 Ry they fall by 2.0e-8 to 2.4e-8, a seventh of the width or less, and even the 700 Ry value less twice this change is inside. That was the rule of the plan; it is evidence for
the error of DFTK, not a bound. **The operator itself:** DFTK's own local pseudopotential and Hartree terms for our density agree with our W in all 112,322 coefficients to 4.1e-14 Ry, 2.14e-9 in the sum of the moduli, which is about our rounding δ.
So structure factor, volume and pseudopotential are tested by code that is not ours; the density was handed over, so nothing is said about it.

**Controls**, fixed in the plan. "Too small" and "above level 3" are relative to the float levels, so a refusal proves nothing about the spectrum; the matrix values are floats too:

| | Wrong input | Result |
|---|---|---|
| 1 | one occupied vector left out at Γ | refused, matrix −0.61u |
| 2 | nu 0.002 Ry above level 3 | refused, matrix −0.0019u |
| 3 | b too small by 1e-4 (1.163067) | refused, "only 1.1633199" |
| 4 | (3)' with one of its two vectors left out | refused, matrix −0.815u |
| 5 | ν' 0.03 Ry above level 3 of (3)' | refused, matrix −0.046u |
| 6 | one coefficient of rho changed by 1e-5 | proven for that operator; misses DFTK by 4.68e-6 Ry, as it must |
| 7 | the same, 1e-6 | proven; misses DFTK by 4.47e-7 Ry |

**What the comparison would not see.** At Γ the DFTK value is 2.4e-8 below the upper end and 1.44e-7 above the lower end. An error that moves the enclosure down by less than 2.4e-8 Ry, or up by less than 1.44e-7, passes.
In the coefficient of controls 6 and 7 that is a change of about 5e-8 or 3e-7. An error that only makes the enclosure wider passes too.

## The new estimate

Measured seconds and widths of (6N), the proven b, 8τ, and the mismatch of the densities, put into the estimator of the screening. The rules for the cases were fixed in the plan.

| Case | s per k-point | grid | orbits | CPU h, (3)' included | width, Ry per cell |
|---|---|---|---|---|---|
| low: fastest k-point | 32.3 | 42 × 42 × 23 | 2028 | **18.3** | 9.88e-4 |
| central: mean | 37.6 | 41 × 41 × 24 | 2093 | **21.9** | 9.66e-4 |
| high: 1.5 × slowest, c_w + 2%, 10 × mismatch | 66.6 | 43 × 43 × 23 | 2112 | **39.1** | 9.95e-4 |

In the central width, 1.0e-5 is the cut tail (8τ, proven bound) and 8e-7 the mismatch; the k-grid error is nearly all the rest. In the high case the grid 41 × 41 × 24 misses the width, 1.05e-3, and a finer grid is needed.
20 CPU h would need 34.3 s per k-point; the second timing had 34.2. (3)' costs 0.06 CPU h and no longer matters.

**Not used for the verdict:** in the mean of 37.6 s, 20.8 s are the two proofs, (6N) and (8N), about 12 CPU h for the grid. The rest is the solver and the density, which prove nothing. A faster solver might bring the run below 20 CPU h. We have not tried it.

## Least certain

1. **The time per k-point.** Three points stand for 2093, they differ by a factor of 1.4, and the machine was busy (load 5 to 6 on 4 CPUs). The verdict sits 10% above its limit, and the second timing falls just below it.
2. **The width.** 9.66e-4 against 1e-3 leaves 3%. For fcc helium the estimator gave 4.0e-4 where the certificate has 5.07e-4. An error of that size here would break the width at this grid and cost more k-points.
3. **The mismatch** was measured on a 6-point grid per direction, not on 41. Even 10 times as much would cost only 8e-6 Ry.
4. **The proof of (3)' above is new.** It has now been read a second time, by a language model of another family, which found no error in the proof or in the values of b. It did not rerun the program. There is no formal proof and no outside reader. Controls 3 to 5 test the code, not the argument.

**Not done:** Brillouin-zone run, energy, certificate file, a k-point where the count is tighter than at Γ, a search for better parameters, a formal proof.

**Corrected on 28 December 2026**, after the second reading; no proven number changed. The count claimed that level 2 lies below ν' (so does the plan). The Temple step had the wrong sign off the diagonal and no condition, and W and W_rat were not kept apart.
Margins in Ry were given in u, and two Ritz values were rounded the wrong way. The density was listed among the inputs that can only cause a refusal or a wide enclosure. In the code, one function now refuses a numpy integer that could have wrapped in 64 bits; the program never passed one.
